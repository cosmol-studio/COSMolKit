//! Shared RDKit ControlC state for native algorithms. Host-managed builds and
//! WebAssembly omit signal registration and polling entirely.

#[cfg(all(feature = "ctrl-c", not(target_arch = "wasm32")))]
pub use native::*;

#[cfg(all(feature = "ctrl-c", not(target_arch = "wasm32")))]
mod native {
    use std::sync::atomic::{AtomicBool, Ordering};

    static ENABLED: AtomicBool = AtomicBool::new(true);

    /// Leave SIGINT and the shared interrupt flag untouched in subsequent CK calls.
    /// Configure this library-wide policy before starting work or while all workers
    /// are idle. It does not uninstall an active handler or cancel running work.
    pub fn disable_ctrl_c() {
        ENABLED.store(false, Ordering::Relaxed);
    }

    /// Allow subsequent CK calls to install RDKit-style SIGINT handlers (default).
    /// Call while workers are idle. This does not itself register a handler.
    pub fn enable_ctrl_c() {
        ENABLED.store(true, Ordering::Relaxed);
    }

    static SOURCE_INTERRUPTED: AtomicBool = AtomicBool::new(false);
    static PREVIOUS_HANDLER: std::sync::atomic::AtomicUsize =
        std::sync::atomic::AtomicUsize::new(libc::SIG_DFL as usize);

    /// Internal source-lifetime guard.
    #[doc(hidden)]
    pub struct ControlCHandler {
        installed: bool,
    }

    impl ControlCHandler {
        pub fn new() -> Option<Self> {
            if !ENABLED.load(Ordering::Relaxed) {
                return Some(Self { installed: false });
            }
            // RDKit✔️✔️:   ControlCHandler() { d_prev_handler = std::signal(SIGINT, signalHandler); }
            // One process-global previous slot, exactly as in upstream (not a
            // per-instance stack). Atomic storage keeps Rust signal access sound.
            // No allocation or mutex in signal context. Constructor does not reset
            // an existing flag; the source only clears it in reset/destruction.
            {
                // SAFETY: static C ABI callback; signal returns the opaque previous
                // handler token, which is stored/reinstalled without dereferencing.
                let previous = unsafe {
                    libc::signal(
                        libc::SIGINT,
                        source_signal_handler as *const () as libc::sighandler_t,
                    )
                };
                if previous == libc::SIG_ERR as libc::sighandler_t {
                    return None;
                }
                PREVIOUS_HANDLER.store(previous as usize, Ordering::SeqCst);
            }
            Some(Self { installed: true })
        }
    }

    impl Drop for ControlCHandler {
        fn drop(&mut self) {
            // A later policy change must neither skip restoration nor arm an inert guard.
            if !self.installed {
                return;
            }
            // RDKit✔️✔️:   ~ControlCHandler() {
            // RDKit✔️✔️:     std::signal(SIGINT, d_prev_handler);
            // RDKit✔️✔️:     d_gotSignal = false;
            // RDKit✔️✔️:   }
            // SAFETY: this is the unchanged opaque token returned by signal(), not
            // a Rust data pointer or a dynamically allocated callback.
            unsafe {
                libc::signal(
                    libc::SIGINT,
                    PREVIOUS_HANDLER.load(Ordering::SeqCst) as libc::sighandler_t,
                );
            }
            SOURCE_INTERRUPTED.store(false, Ordering::SeqCst);
        }
    }
    pub fn got_signal() -> bool {
        // BEGIN RDKIT CPP FUNCTION source_got_signal (RDGeneral/ControlCHandler.h)
        // RDKit❗✔️:   static bool getGotSignal() { return d_gotSignal; }
        // END RDKIT CPP FUNCTION source_got_signal

        ENABLED.load(Ordering::Relaxed) && SOURCE_INTERRUPTED.load(Ordering::SeqCst)
    }
    extern "C" fn source_signal_handler(signal_number: libc::c_int) {
        // BEGIN RDKIT CPP FUNCTION source_signal_handler (RDGeneral/ControlCHandler.h)
        // RDKit❗✔️:   static void signalHandler(int signalNumber) {
        // RDKit❗✔️:     if (signalNumber == SIGINT) {
        // RDKit❗✔️:       d_gotSignal = true;
        // RDKit❗✔️:       std::signal(SIGINT, d_prev_handler);
        // RDKit❗✔️:     }
        // RDKit❗✔️:   }
        // END RDKIT CPP FUNCTION source_signal_handler

        if signal_number == libc::SIGINT {
            SOURCE_INTERRUPTED.store(true, Ordering::SeqCst);
            // Safety: re-install the source static previous handler token.
            unsafe {
                libc::signal(
                    libc::SIGINT,
                    PREVIOUS_HANDLER.load(Ordering::SeqCst) as libc::sighandler_t,
                );
            }
        }
    }
    pub fn reset() -> bool {
        if !ENABLED.load(Ordering::Relaxed) {
            return true;
        }
        // BEGIN RDKIT CPP FUNCTION RDKit::ControlCHandler::reset_native
        // RDKit❗✔️:   static void reset() {
        // RDKit❗✔️:     d_gotSignal = false;
        // RDKit❗✔️:     std::signal(SIGINT, signalHandler);
        // RDKit❗✔️:   }
        // END RDKIT CPP FUNCTION RDKit::ControlCHandler::reset_native
        SOURCE_INTERRUPTED.store(false, Ordering::SeqCst);
        // Safety: static C ABI callback, the existing lock-free flag and signal reset.
        let previous = unsafe {
            libc::signal(
                libc::SIGINT,
                source_signal_handler as *const () as libc::sighandler_t,
            )
        };
        // Windows declares SIG_ERR as c_int, while signal() returns sighandler_t.
        // Convert the -1 sentinel to the return type without narrowing its bits.
        previous != libc::SIG_ERR as libc::sighandler_t
    }
}

#[cfg(any(not(feature = "ctrl-c"), target_arch = "wasm32"))]
pub use inactive::*;

#[cfg(any(not(feature = "ctrl-c"), target_arch = "wasm32"))]
mod inactive {
    #[cfg(feature = "ctrl-c")]
    pub fn enable_ctrl_c() {}
    #[cfg(feature = "ctrl-c")]
    pub fn disable_ctrl_c() {}
    pub struct ControlCHandler;
    impl ControlCHandler {
        pub fn new() -> Option<Self> {
            Some(Self)
        }
    }
    pub fn got_signal() -> bool {
        false
    }
    pub fn reset() -> bool {
        true
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    #[test]
    fn scoped_handler_restores_native_handler_and_clears_signal() {
        const CHILD: &str = "CK_SCOPED_SIGNAL_REGRESSION_CHILD";
        if std::env::var_os(CHILD).is_none() {
            let status = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact", "source_control_c::tests::scoped_handler_restores_native_handler_and_clears_signal", "--nocapture"])
                .env(CHILD, "1").status().unwrap();
            assert!(status.success());
            return;
        }
        // Isolated child: never change the test runner's global SIGINT policy.
        unsafe {
            libc::signal(libc::SIGINT, libc::SIG_IGN);
        }
        {
            let _handler = super::ControlCHandler::new().unwrap();
            assert!(!super::got_signal());
            assert_eq!(unsafe { libc::raise(libc::SIGINT) }, 0);
            assert_eq!(super::got_signal(), cfg!(feature = "ctrl-c"));
        }
        assert!(!super::got_signal());
        assert_eq!(
            unsafe { libc::signal(libc::SIGINT, libc::SIG_IGN) },
            libc::SIG_IGN
        );
        #[cfg(feature = "ctrl-c")]
        {
            // An active guard still owes restoration after disabling.
            let active = super::ControlCHandler::new().unwrap();
            super::disable_ctrl_c();
            drop(active);
            assert_eq!(
                unsafe { libc::signal(libc::SIGINT, libc::SIG_DFL) },
                libc::SIG_IGN
            );

            // An inert guard must not restore the previous guard's SIG_IGN.
            let inert = super::ControlCHandler::new().unwrap();
            assert!(super::reset());
            super::enable_ctrl_c();
            drop(inert);
            assert_eq!(
                unsafe { libc::signal(libc::SIGINT, libc::SIG_IGN) },
                libc::SIG_DFL
            );

            // Disabled calls neither observe nor clear a pending interrupt.
            let _active = super::ControlCHandler::new().unwrap();
            assert_eq!(unsafe { libc::raise(libc::SIGINT) }, 0);
            super::disable_ctrl_c();
            assert!(!super::got_signal());
            assert!(super::reset());
            drop(super::ControlCHandler::new().unwrap());
            super::enable_ctrl_c();
            assert!(super::got_signal());
        }
    }
}
