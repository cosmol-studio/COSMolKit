//! Numeric spelling shared by the two Python CCD readers.

use std::borrow::Cow;

/// CPython 3.13.12, Objects/unicodeobject.c,
/// _PyUnicode_TransformDecimalAndSpaceToASCII. The Unicode 15.1 decimal
/// sets come in runs of ten. Extracted from that interpreter with
/// [hex(i) for i in range(128, 0x110000) if unicodedata.decimal(chr(i), None) == 0].
/// The union of the runs was checked against all its non-ASCII decimal values.
fn decimal_digit(c: char) -> Option<char> {
    const ZEROS: &[u32] = &[
        0x660, 0x6f0, 0x7c0, 0x966, 0x9e6, 0xa66, 0xae6, 0xb66, 0xbe6, 0xc66, 0xce6, 0xd66, 0xde6,
        0xe50, 0xed0, 0xf20, 0x1040, 0x1090, 0x17e0, 0x1810, 0x1946, 0x19d0, 0x1a80, 0x1a90,
        0x1b50, 0x1bb0, 0x1c40, 0x1c50, 0xa620, 0xa8d0, 0xa900, 0xa9d0, 0xa9f0, 0xaa50, 0xabf0,
        0xff10, 0x104a0, 0x10d30, 0x11066, 0x110f0, 0x11136, 0x111d0, 0x112f0, 0x11450, 0x114d0,
        0x11650, 0x116c0, 0x11730, 0x118e0, 0x11950, 0x11c50, 0x11d50, 0x11da0, 0x11f50, 0x16a60,
        0x16ac0, 0x16b50, 0x1d7ce, 0x1d7d8, 0x1d7e2, 0x1d7ec, 0x1d7f6, 0x1e140, 0x1e2f0, 0x1e4f0,
        0x1e950, 0x1fbf0,
    ];
    let code = u32::from(c);
    let n = ZEROS.partition_point(|&z| z <= code);
    let digit = code - ZEROS[n.checked_sub(1)?];
    char::from_digit(digit, 10)
}

/// Normalize a Python decimal spelling before parsing as an integer or float.
/// CPython 3.13.12, Objects/floatobject.c 158–244, Objects/longobject.c
/// 3114–3139 and Python/pystrtod.c _Py_string_to_number_with_underscores.
/// Both types admit underscores only between decimal digits. ASCII without
/// separators needs no allocation. The Rust parser checks the remaining grammar.
pub(super) fn numeric_text(input: &str) -> Option<Cow<'_, str>> {
    let text = input.trim();
    if text.is_ascii() && !text.contains('_') {
        return Some(Cow::Borrowed(text));
    }
    let mut normalized = String::with_capacity(text.len());
    let mut digit = false;
    let mut after_separator = false;
    for c in text.chars() {
        let c = if c.is_ascii() { c } else { decimal_digit(c)? };
        if after_separator && !c.is_ascii_digit() {
            return None;
        }
        after_separator = c == '_';
        if after_separator {
            if !digit {
                return None;
            }
        } else {
            normalized.push(c);
        }
        digit = c.is_ascii_digit();
    }
    (!after_separator).then_some(Cow::Owned(normalized))
}
