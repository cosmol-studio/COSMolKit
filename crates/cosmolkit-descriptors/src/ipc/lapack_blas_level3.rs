// Copyright (c) 2011-2014, The OpenBLAS Project
// Copyright (c) 2015, The OpenBLAS Project
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//    1. Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//
//    2. Redistributions in binary form must reproduce the above copyright
//       notice, this list of conditions and the following disclaimer in
//       the documentation and/or other materials provided with the
//       distribution.
//    3. Neither the name of the OpenBLAS project nor the names of
//       its contributors may be used to endorse or promote products
//       derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
// DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
// SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
// CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
// OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE
// USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

//! Single-thread Haswell BLAS3 numerical paths from OpenBLAS
//! 446c436e10450c348169808f1a6b3fae0925c9f7. Storage is column major.
//! FMA lanes, source reductions and packed workspaces are explicit. The source
//! Haswell block dimensions are fixed; inputs otherwise use original storage.
use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Transpose {
    NoTrans,
    Trans,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Side {
    Left,
    Right,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Triangle {
    Upper,
    Lower,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Diagonal {
    Unit,
    NonUnit,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Blas3Error {
    InvalidArgument {
        routine: &'static str,
        argument: u8,
    },
    StorageTooShort {
        routine: &'static str,
        matrix: &'static str,
        required: usize,
        actual: usize,
    },
    DimensionOverflow,
}
impl fmt::Display for Blas3Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidArgument { routine, argument } => {
                write!(f, "{routine} argument {argument} is invalid")
            }
            Self::StorageTooShort {
                routine,
                matrix,
                required,
                actual,
            } => write!(
                f,
                "{routine} {matrix} storage requires {required} entries, got {actual}"
            ),
            Self::DimensionOverflow => {
                f.write_str("BLAS3 matrix dimensions overflow the index range")
            }
        }
    }
}
impl std::error::Error for Blas3Error {}
const P: usize = 512;
const Q: usize = 256;
// parameter.c initializes R from the32MiB buffer and aligned packed A:
// OpenBLAS✔️✔️:   dgemm_r = (((BUFFER_SIZE - ((DGEMM_P * DGEMM_Q *  8 + GEMM_OFFSET_A + GEMM_ALIGN) & ~GEMM_ALIGN)) / (DGEMM_Q *  8)) - 15) & ~15;
const R: usize = 15856;

pub(super) use super::lapack_blas::MatrixSource;
impl<'a> MatrixSource<'a> {
    fn matrix(self, ld: usize, trans: Transpose) -> Matrix<'a> {
        match self {
            Self::Separate(data) => Matrix {
                separate: Some(data),
                offset: 0,
                ld,
                trans,
            },
            Self::Within(offset) => Matrix {
                separate: None,
                offset,
                ld,
                trans,
            },
        }
    }
}
#[derive(Clone, Copy)]
struct Matrix<'a> {
    separate: Option<&'a [f64]>,
    offset: usize,
    ld: usize,
    trans: Transpose,
}
impl<'a> Matrix<'a> {
    #[inline]
    fn get(self, shared: &[f64], row: usize, col: usize) -> f64 {
        let (row, col) = if self.trans == Transpose::NoTrans {
            (row, col)
        } else {
            (col, row)
        };
        self.separate.unwrap_or(shared)[self.offset + row + col * self.ld]
    }
}
fn leading(routine: &'static str, rows: usize, ld: usize, argument: u8) -> Result<(), Blas3Error> {
    if ld < rows.max(1) {
        Err(Blas3Error::InvalidArgument { routine, argument })
    } else {
        Ok(())
    }
}
fn storage(
    routine: &'static str,
    name: &'static str,
    rows: usize,
    cols: usize,
    ld: usize,
    offset: usize,
    len: usize,
    arg: u8,
) -> Result<(), Blas3Error> {
    leading(routine, rows, ld, arg)?;
    if rows == 0 || cols == 0 {
        return Ok(());
    }
    let required = (cols - 1)
        .checked_mul(ld)
        .and_then(|x| x.checked_add(rows))
        .and_then(|x| x.checked_add(offset))
        .filter(|&x| x <= isize::MAX as usize)
        .ok_or(Blas3Error::DimensionOverflow)?;
    if required > len {
        return Err(Blas3Error::StorageTooShort {
            routine,
            matrix: name,
            required,
            actual: len,
        });
    }
    Ok(())
}
fn op_storage(
    routine: &'static str,
    name: &'static str,
    rows: usize,
    cols: usize,
    a: Matrix<'_>,
    shared_len: usize,
    arg: u8,
) -> Result<(), Blas3Error> {
    let (rows, cols) = if a.trans == Transpose::NoTrans {
        (rows, cols)
    } else {
        (cols, rows)
    };
    storage(
        routine,
        name,
        rows,
        cols,
        a.ld,
        a.offset,
        a.separate.map_or(shared_len, <[f64]>::len),
        arg,
    )
}
fn independent(
    rows_a: usize,
    cols_a: usize,
    a: Matrix<'_>,
    rows_c: usize,
    cols_c: usize,
    c_offset: usize,
    ldc: usize,
    routine: &'static str,
    arg: u8,
) -> Result<(), Blas3Error> {
    if rows_a == 0 || cols_a == 0 || rows_c == 0 || cols_c == 0 {
        return Ok(());
    }
    if a.separate.is_some() {
        return Ok(());
    }
    let (rows_a, cols_a) = if a.trans == Transpose::NoTrans {
        (rows_a, cols_a)
    } else {
        (cols_a, rows_a)
    };
    let (mut i, mut j) = (0, 0);
    while i < cols_a && j < cols_c {
        let aa = a.offset + i * a.ld;
        let cc = c_offset + j * ldc;
        if aa + rows_a <= cc {
            i += 1;
        } else if cc + rows_c <= aa {
            j += 1;
        } else {
            return Err(Blas3Error::InvalidArgument {
                routine,
                argument: arg,
            });
        }
    }
    Ok(())
}
#[inline]
fn row_tile(m: usize) -> usize {
    if m >= 4 {
        4
    } else if m >= 2 {
        2
    } else {
        1
    }
}
fn col_tile(n: usize) -> usize {
    if n >= 8 {
        8
    } else if n >= 4 {
        4
    } else if n >= 2 {
        2
    } else {
        1
    }
}
// Dynamic driver uses3*GEMM_UNROLL_N, then GEMM_UNROLL_N, then remainder.
fn driver_columns(n: usize) -> usize {
    if n >= 24 {
        24
    } else if n > 8 {
        8
    } else {
        n
    }
}
fn driver_chunks(mut start: usize, end: usize) -> impl Iterator<Item = (usize, usize)> {
    std::iter::from_fn(move || {
        if start >= end {
            None
        } else {
            let w = driver_columns(end - start);
            let old = start;
            start += w;
            Some((old, w))
        }
    })
}
fn panel_size(m: usize, align: usize) -> usize {
    if m >= 2 * P {
        P
    } else if m > P {
        (m / 2).div_ceil(align) * align
    } else {
        m
    }
}
fn scale(m: usize, n: usize, beta: f64, c: &mut [f64], offset: usize, ldc: usize) {
    // OpenBLAS❗✔️: /*********************************************************************/
    // OpenBLAS❗✔️: /* Copyright 2009, 2010 The University of Texas at Austin.           */
    // OpenBLAS❗✔️: /* All rights reserved.                                              */
    // OpenBLAS❗✔️: /*                                                                   */
    // OpenBLAS❗✔️: /* Redistribution and use in source and binary forms, with or        */
    // OpenBLAS❗✔️: /* without modification, are permitted provided that the following   */
    // OpenBLAS❗✔️: /* conditions are met:                                               */
    // OpenBLAS❗✔️: /*                                                                   */
    // OpenBLAS❗✔️: /*   1. Redistributions of source code must retain the above         */
    // OpenBLAS❗✔️: /*      copyright notice, this list of conditions and the following  */
    // OpenBLAS❗✔️: /*      disclaimer.                                                  */
    // OpenBLAS❗✔️: /*                                                                   */
    // OpenBLAS❗✔️: /*   2. Redistributions in binary form must reproduce the above      */
    // OpenBLAS❗✔️: /*      copyright notice, this list of conditions and the following  */
    // OpenBLAS❗✔️: /*      disclaimer in the documentation and/or other materials       */
    // OpenBLAS❗✔️: /*      provided with the distribution.                              */
    // OpenBLAS❗✔️: /*                                                                   */
    // OpenBLAS❗✔️: /*    THIS  SOFTWARE IS PROVIDED  BY THE  UNIVERSITY OF  TEXAS AT    */
    // OpenBLAS❗✔️: /*    AUSTIN  ``AS IS''  AND ANY  EXPRESS OR  IMPLIED WARRANTIES,    */
    // OpenBLAS❗✔️: /*    INCLUDING, BUT  NOT LIMITED  TO, THE IMPLIED  WARRANTIES OF    */
    // OpenBLAS❗✔️: /*    MERCHANTABILITY  AND FITNESS FOR  A PARTICULAR  PURPOSE ARE    */
    // OpenBLAS❗✔️: /*    DISCLAIMED.  IN  NO EVENT SHALL THE UNIVERSITY  OF TEXAS AT    */
    // OpenBLAS❗✔️: /*    AUSTIN OR CONTRIBUTORS BE  LIABLE FOR ANY DIRECT, INDIRECT,    */
    // OpenBLAS❗✔️: /*    INCIDENTAL,  SPECIAL, EXEMPLARY,  OR  CONSEQUENTIAL DAMAGES    */
    // OpenBLAS❗✔️: /*    (INCLUDING, BUT  NOT LIMITED TO,  PROCUREMENT OF SUBSTITUTE    */
    // OpenBLAS❗✔️: /*    GOODS  OR  SERVICES; LOSS  OF  USE,  DATA,  OR PROFITS;  OR    */
    // OpenBLAS❗✔️: /*    BUSINESS INTERRUPTION) HOWEVER CAUSED  AND ON ANY THEORY OF    */
    // OpenBLAS❗✔️: /*    LIABILITY, WHETHER  IN CONTRACT, STRICT  LIABILITY, OR TORT    */
    // OpenBLAS❗✔️: /*    (INCLUDING NEGLIGENCE OR OTHERWISE)  ARISING IN ANY WAY OUT    */
    // OpenBLAS❗✔️: /*    OF  THE  USE OF  THIS  SOFTWARE,  EVEN  IF ADVISED  OF  THE    */
    // OpenBLAS❗✔️: /*    POSSIBILITY OF SUCH DAMAGE.                                    */
    // OpenBLAS❗✔️: /*                                                                   */
    // OpenBLAS❗✔️: /* The views and conclusions contained in the software and           */
    // OpenBLAS❗✔️: /* documentation are those of the authors and should not be          */
    // OpenBLAS❗✔️: /* interpreted as representing official policies, either expressed   */
    // OpenBLAS❗✔️: /* or implied, of The University of Texas at Austin.                 */
    // OpenBLAS❗✔️: /*********************************************************************/
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #include "common.h"
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #include <immintrin.h>
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: int CNAME(BLASLONG m, BLASLONG n, BLASLONG dummy1, FLOAT beta,
    // OpenBLAS❗✔️: 	  FLOAT *dummy2, BLASLONG dummy3, FLOAT *dummy4, BLASLONG dummy5,
    // OpenBLAS❗✔️: 	  FLOAT *c, BLASLONG ldc){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   BLASLONG i, j;
    // OpenBLAS❗✔️:   FLOAT *c_offset1, *c_offset;
    // OpenBLAS❗✔️:   FLOAT ctemp1, ctemp2, ctemp3, ctemp4;
    // OpenBLAS❗✔️:   FLOAT ctemp5, ctemp6, ctemp7, ctemp8;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   /* fast path.. just zero the whole matrix */
    // OpenBLAS❗✔️:   if (m == ldc && beta == ZERO) {
    // OpenBLAS❗✔️: 	memset(c, 0, m * n * sizeof(FLOAT));
    // OpenBLAS❗✔️: 	return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (m == 0 || n == 0)
    // OpenBLAS❗✔️: 	return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   c_offset = c;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (beta == ZERO){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     j = n;
    // OpenBLAS❗✔️:     do {
    // OpenBLAS❗✔️:       c_offset1 = c_offset;
    // OpenBLAS❗✔️:       c_offset += ldc;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       i = m;
    // OpenBLAS❗✔️: #ifdef __AVX2__
    // OpenBLAS❗✔️: #ifdef __AVX512CD__
    // OpenBLAS❗✔️:       while (i >= 32) {
    // OpenBLAS❗✔️: 	  __m512d z_zero = _mm512_setzero_pd();
    // OpenBLAS❗✔️: 	  _mm512_storeu_pd(c_offset1, z_zero);
    // OpenBLAS❗✔️: 	  _mm512_storeu_pd(c_offset1 + 8, z_zero);
    // OpenBLAS❗✔️: 	  _mm512_storeu_pd(c_offset1 + 16, z_zero);
    // OpenBLAS❗✔️: 	  _mm512_storeu_pd(c_offset1 + 24 , z_zero);
    // OpenBLAS❗✔️: 	  c_offset1 += 32;
    // OpenBLAS❗✔️: 	  i -= 32;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:       while (i >= 8) {
    // OpenBLAS❗✔️: #ifdef __AVX512CD__
    // OpenBLAS❗✔️: 	  __m512d z_zero = _mm512_setzero_pd();
    // OpenBLAS❗✔️: 	  _mm512_storeu_pd(c_offset1, z_zero);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	 __m256d y_zero = _mm256_setzero_pd();
    // OpenBLAS❗✔️: 	 _mm256_storeu_pd(c_offset1, y_zero);
    // OpenBLAS❗✔️: 	 _mm256_storeu_pd(c_offset1 + 4, y_zero);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	  c_offset1 += 8;
    // OpenBLAS❗✔️: 	  i -= 8;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:       while (i > 0) {
    // OpenBLAS❗✔️: 	  *c_offset1 = ZERO;
    // OpenBLAS❗✔️: 	  c_offset1 ++;
    // OpenBLAS❗✔️: 	  i --;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:       j --;
    // OpenBLAS❗✔️:     } while (j > 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   } else {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     j = n;
    // OpenBLAS❗✔️:     do {
    // OpenBLAS❗✔️:       c_offset1 = c_offset;
    // OpenBLAS❗✔️:       c_offset += ldc;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       i = (m >> 3);
    // OpenBLAS❗✔️:       if (i > 0){
    // OpenBLAS❗✔️: 	do {
    // OpenBLAS❗✔️: 	  ctemp1 = *(c_offset1 + 0);
    // OpenBLAS❗✔️: 	  ctemp2 = *(c_offset1 + 1);
    // OpenBLAS❗✔️: 	  ctemp3 = *(c_offset1 + 2);
    // OpenBLAS❗✔️: 	  ctemp4 = *(c_offset1 + 3);
    // OpenBLAS❗✔️: 	  ctemp5 = *(c_offset1 + 4);
    // OpenBLAS❗✔️: 	  ctemp6 = *(c_offset1 + 5);
    // OpenBLAS❗✔️: 	  ctemp7 = *(c_offset1 + 6);
    // OpenBLAS❗✔️: 	  ctemp8 = *(c_offset1 + 7);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  ctemp1 *= beta;
    // OpenBLAS❗✔️: 	  ctemp2 *= beta;
    // OpenBLAS❗✔️: 	  ctemp3 *= beta;
    // OpenBLAS❗✔️: 	  ctemp4 *= beta;
    // OpenBLAS❗✔️: 	  ctemp5 *= beta;
    // OpenBLAS❗✔️: 	  ctemp6 *= beta;
    // OpenBLAS❗✔️: 	  ctemp7 *= beta;
    // OpenBLAS❗✔️: 	  ctemp8 *= beta;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  *(c_offset1 + 0) = ctemp1;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 1) = ctemp2;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 2) = ctemp3;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 3) = ctemp4;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 4) = ctemp5;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 5) = ctemp6;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 6) = ctemp7;
    // OpenBLAS❗✔️: 	  *(c_offset1 + 7) = ctemp8;
    // OpenBLAS❗✔️: 	  c_offset1 += 8;
    // OpenBLAS❗✔️: 	  i --;
    // OpenBLAS❗✔️: 	} while (i > 0);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       i = (m & 7);
    // OpenBLAS❗✔️:       if (i > 0){
    // OpenBLAS❗✔️: 	do {
    // OpenBLAS❗✔️: 	  ctemp1 = *c_offset1;
    // OpenBLAS❗✔️: 	  ctemp1 *= beta;
    // OpenBLAS❗✔️: 	  *c_offset1 = ctemp1;
    // OpenBLAS❗✔️: 	  c_offset1 ++;
    // OpenBLAS❗✔️: 	  i --;
    // OpenBLAS❗✔️: 	} while (i > 0);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:       j --;
    // OpenBLAS❗✔️:     } while (j > 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:   return 0;
    // OpenBLAS❗✔️: };
    if beta == 1. {
        return;
    }
    for j in 0..n {
        for i in 0..m {
            let x = &mut c[offset + i + j * ldc];
            *x = if beta == 0. { 0. } else { *x * beta };
        }
    }
}
fn pack_a(
    m: usize,
    k: usize,
    a: Matrix<'_>,
    shared: &[f64],
    row: usize,
    col: usize,
    out: &mut [f64],
) {
    // Haswell GEMMINCOPY uses generic/gemm_ncopy_4.c; transpose uses
    // generic/gemm_tcopy_4.c. Their packed row blocks are4/2/1.
    // OpenBLAS✔️✔️: int CNAME(BLASLONG m, BLASLONG n, FLOAT *a, BLASLONG lda, FLOAT *b){
    // OpenBLAS✔️✔️:   BLASLONG i, j;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   FLOAT *a_offset, *a_offset1, *a_offset2, *a_offset3, *a_offset4;
    // OpenBLAS✔️✔️:   FLOAT *b_offset;
    // OpenBLAS✔️✔️:   FLOAT  ctemp1,  ctemp2,  ctemp3,  ctemp4;
    // OpenBLAS✔️✔️:   FLOAT  ctemp5,  ctemp6,  ctemp7,  ctemp8;
    // OpenBLAS✔️✔️:   FLOAT  ctemp9, ctemp10, ctemp11, ctemp12;
    // OpenBLAS✔️✔️:   FLOAT ctemp13, ctemp14, ctemp15, ctemp16;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   a_offset = a;
    // OpenBLAS✔️✔️:   b_offset = b;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   j = (n >> 2);
    // OpenBLAS✔️✔️:   if (j > 0){
    // OpenBLAS✔️✔️:     do{
    // OpenBLAS✔️✔️:       a_offset1  = a_offset;
    // OpenBLAS✔️✔️:       a_offset2  = a_offset1 + lda;
    // OpenBLAS✔️✔️:       a_offset3  = a_offset2 + lda;
    // OpenBLAS✔️✔️:       a_offset4  = a_offset3 + lda;
    // OpenBLAS✔️✔️:       a_offset += 4 * lda;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       i = (m >> 2);
    // OpenBLAS✔️✔️:       if (i > 0){
    // OpenBLAS✔️✔️: 	do{
    // OpenBLAS✔️✔️: 	  ctemp1  = *(a_offset1 + 0);
    // OpenBLAS✔️✔️: 	  ctemp2  = *(a_offset1 + 1);
    // OpenBLAS✔️✔️: 	  ctemp3  = *(a_offset1 + 2);
    // OpenBLAS✔️✔️: 	  ctemp4  = *(a_offset1 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  ctemp5  = *(a_offset2 + 0);
    // OpenBLAS✔️✔️: 	  ctemp6  = *(a_offset2 + 1);
    // OpenBLAS✔️✔️: 	  ctemp7  = *(a_offset2 + 2);
    // OpenBLAS✔️✔️: 	  ctemp8  = *(a_offset2 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  ctemp9  = *(a_offset3 + 0);
    // OpenBLAS✔️✔️: 	  ctemp10 = *(a_offset3 + 1);
    // OpenBLAS✔️✔️: 	  ctemp11 = *(a_offset3 + 2);
    // OpenBLAS✔️✔️: 	  ctemp12 = *(a_offset3 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  ctemp13 = *(a_offset4 + 0);
    // OpenBLAS✔️✔️: 	  ctemp14 = *(a_offset4 + 1);
    // OpenBLAS✔️✔️: 	  ctemp15 = *(a_offset4 + 2);
    // OpenBLAS✔️✔️: 	  ctemp16 = *(a_offset4 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset +  0) = ctemp1;
    // OpenBLAS✔️✔️: 	  *(b_offset +  1) = ctemp5;
    // OpenBLAS✔️✔️: 	  *(b_offset +  2) = ctemp9;
    // OpenBLAS✔️✔️: 	  *(b_offset +  3) = ctemp13;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset +  4) = ctemp2;
    // OpenBLAS✔️✔️: 	  *(b_offset +  5) = ctemp6;
    // OpenBLAS✔️✔️: 	  *(b_offset +  6) = ctemp10;
    // OpenBLAS✔️✔️: 	  *(b_offset +  7) = ctemp14;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset +  8) = ctemp3;
    // OpenBLAS✔️✔️: 	  *(b_offset +  9) = ctemp7;
    // OpenBLAS✔️✔️: 	  *(b_offset + 10) = ctemp11;
    // OpenBLAS✔️✔️: 	  *(b_offset + 11) = ctemp15;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset + 12) = ctemp4;
    // OpenBLAS✔️✔️: 	  *(b_offset + 13) = ctemp8;
    // OpenBLAS✔️✔️: 	  *(b_offset + 14) = ctemp12;
    // OpenBLAS✔️✔️: 	  *(b_offset + 15) = ctemp16;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  a_offset1 += 4;
    // OpenBLAS✔️✔️: 	  a_offset2 += 4;
    // OpenBLAS✔️✔️: 	  a_offset3 += 4;
    // OpenBLAS✔️✔️: 	  a_offset4 += 4;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  b_offset += 16;
    // OpenBLAS✔️✔️: 	  i --;
    // OpenBLAS✔️✔️: 	}while(i > 0);
    // OpenBLAS✔️✔️:       }
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       i = (m & 3);
    // OpenBLAS✔️✔️:       if (i > 0){
    // OpenBLAS✔️✔️: 	do{
    // OpenBLAS✔️✔️: 	  ctemp1  = *(a_offset1 + 0);
    // OpenBLAS✔️✔️: 	  ctemp5  = *(a_offset2 + 0);
    // OpenBLAS✔️✔️: 	  ctemp9  = *(a_offset3 + 0);
    // OpenBLAS✔️✔️: 	  ctemp13 = *(a_offset4 + 0);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset +  0) = ctemp1;
    // OpenBLAS✔️✔️: 	  *(b_offset +  1) = ctemp5;
    // OpenBLAS✔️✔️: 	  *(b_offset +  2) = ctemp9;
    // OpenBLAS✔️✔️: 	  *(b_offset +  3) = ctemp13;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  a_offset1 ++;
    // OpenBLAS✔️✔️: 	  a_offset2 ++;
    // OpenBLAS✔️✔️: 	  a_offset3 ++;
    // OpenBLAS✔️✔️: 	  a_offset4 ++;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  b_offset += 4;
    // OpenBLAS✔️✔️: 	  i --;
    // OpenBLAS✔️✔️: 	}while(i > 0);
    // OpenBLAS✔️✔️:       }
    // OpenBLAS✔️✔️:       j--;
    // OpenBLAS✔️✔️:     }while(j > 0);
    // OpenBLAS✔️✔️:   } /* end of if(j > 0) */
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   if (n & 2){
    // OpenBLAS✔️✔️:     a_offset1  = a_offset;
    // OpenBLAS✔️✔️:     a_offset2  = a_offset1 + lda;
    // OpenBLAS✔️✔️: int CNAME(BLASLONG m, BLASLONG n, FLOAT *a, BLASLONG lda, FLOAT *b){
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   BLASLONG i, j;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   FLOAT *a_offset, *a_offset1, *a_offset2, *a_offset3, *a_offset4;
    // OpenBLAS✔️✔️:   FLOAT *b_offset, *b_offset1, *b_offset2, *b_offset3;
    // OpenBLAS✔️✔️:   FLOAT  ctemp1,  ctemp2,  ctemp3,  ctemp4;
    // OpenBLAS✔️✔️:   FLOAT  ctemp5,  ctemp6,  ctemp7,  ctemp8;
    // OpenBLAS✔️✔️:   FLOAT  ctemp9, ctemp10, ctemp11, ctemp12;
    // OpenBLAS✔️✔️:   FLOAT ctemp13, ctemp14, ctemp15, ctemp16;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   a_offset   = a;
    // OpenBLAS✔️✔️:   b_offset   = b;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   b_offset2  = b + m  * (n & ~3);
    // OpenBLAS✔️✔️:   b_offset3  = b + m  * (n & ~1);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   j = (m >> 2);
    // OpenBLAS✔️✔️:   if (j > 0){
    // OpenBLAS✔️✔️:     do{
    // OpenBLAS✔️✔️:       a_offset1  = a_offset;
    // OpenBLAS✔️✔️:       a_offset2  = a_offset1 + lda;
    // OpenBLAS✔️✔️:       a_offset3  = a_offset2 + lda;
    // OpenBLAS✔️✔️:       a_offset4  = a_offset3 + lda;
    // OpenBLAS✔️✔️:       a_offset  += 4 * lda;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       b_offset1  = b_offset;
    // OpenBLAS✔️✔️:       b_offset  += 16;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       i = (n >> 2);
    // OpenBLAS✔️✔️:       if (i > 0){
    // OpenBLAS✔️✔️: 	do{
    // OpenBLAS✔️✔️: 	  ctemp1  = *(a_offset1 + 0);
    // OpenBLAS✔️✔️: 	  ctemp2  = *(a_offset1 + 1);
    // OpenBLAS✔️✔️: 	  ctemp3  = *(a_offset1 + 2);
    // OpenBLAS✔️✔️: 	  ctemp4  = *(a_offset1 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  ctemp5  = *(a_offset2 + 0);
    // OpenBLAS✔️✔️: 	  ctemp6  = *(a_offset2 + 1);
    // OpenBLAS✔️✔️: 	  ctemp7  = *(a_offset2 + 2);
    // OpenBLAS✔️✔️: 	  ctemp8  = *(a_offset2 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  ctemp9  = *(a_offset3 + 0);
    // OpenBLAS✔️✔️: 	  ctemp10 = *(a_offset3 + 1);
    // OpenBLAS✔️✔️: 	  ctemp11 = *(a_offset3 + 2);
    // OpenBLAS✔️✔️: 	  ctemp12 = *(a_offset3 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  ctemp13 = *(a_offset4 + 0);
    // OpenBLAS✔️✔️: 	  ctemp14 = *(a_offset4 + 1);
    // OpenBLAS✔️✔️: 	  ctemp15 = *(a_offset4 + 2);
    // OpenBLAS✔️✔️: 	  ctemp16 = *(a_offset4 + 3);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  a_offset1 += 4;
    // OpenBLAS✔️✔️: 	  a_offset2 += 4;
    // OpenBLAS✔️✔️: 	  a_offset3 += 4;
    // OpenBLAS✔️✔️: 	  a_offset4 += 4;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  0) = ctemp1;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  1) = ctemp2;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  2) = ctemp3;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  3) = ctemp4;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  4) = ctemp5;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  5) = ctemp6;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  6) = ctemp7;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  7) = ctemp8;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  8) = ctemp9;
    // OpenBLAS✔️✔️: 	  *(b_offset1 +  9) = ctemp10;
    // OpenBLAS✔️✔️: 	  *(b_offset1 + 10) = ctemp11;
    // OpenBLAS✔️✔️: 	  *(b_offset1 + 11) = ctemp12;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  *(b_offset1 + 12) = ctemp13;
    // OpenBLAS✔️✔️: 	  *(b_offset1 + 13) = ctemp14;
    // OpenBLAS✔️✔️: 	  *(b_offset1 + 14) = ctemp15;
    // OpenBLAS✔️✔️: 	  *(b_offset1 + 15) = ctemp16;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	  b_offset1 += m * 4;
    // OpenBLAS✔️✔️: 	  i --;
    // OpenBLAS✔️✔️: 	}while(i > 0);
    // OpenBLAS✔️✔️:       }
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       if (n & 2) {
    // OpenBLAS✔️✔️: 	ctemp1  = *(a_offset1 + 0);
    // OpenBLAS✔️✔️: 	ctemp2  = *(a_offset1 + 1);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	ctemp3  = *(a_offset2 + 0);
    // OpenBLAS✔️✔️: 	ctemp4  = *(a_offset2 + 1);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	ctemp5  = *(a_offset3 + 0);
    // OpenBLAS✔️✔️: 	ctemp6  = *(a_offset3 + 1);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	ctemp7  = *(a_offset4 + 0);
    // OpenBLAS✔️✔️: 	ctemp8  = *(a_offset4 + 1);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	a_offset1 += 2;
    // OpenBLAS✔️✔️: 	a_offset2 += 2;
    // OpenBLAS✔️✔️: 	a_offset3 += 2;
    // OpenBLAS✔️✔️: 	a_offset4 += 2;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	*(b_offset2 +  0) = ctemp1;
    let (mut i, mut p) = (0, 0);
    while i < m {
        let h = row_tile(m - i);
        if a.trans == Transpose::NoTrans {
            let source = a.separate.unwrap_or(shared);
            for l in 0..k {
                let begin = a.offset + row + i + (col + l) * a.ld;
                out[p..p + h].copy_from_slice(&source[begin..begin + h]);
                p += h;
            }
        } else {
            for l in 0..k {
                for ii in 0..h {
                    out[p] = a.get(shared, row + i + ii, col + l);
                    p += 1;
                }
            }
        }
        i += h;
    }
}
fn pack_b(
    k: usize,
    n: usize,
    b: Matrix<'_>,
    shared: &[f64],
    row: usize,
    col: usize,
    out: &mut [f64],
) {
    // Haswell KERNEL: DGEMMONCOPY=dgemm_ncopy_8_skylakex.c;
    // DGEMMOTCOPY=generic/gemm_tcopy_8.c. Both yield8/4/2/1 column blocks.
    // OpenBLAS✔️✔️: (BLASLONG m, BLASLONG n, IFLOAT *a, BLASLONG lda, IFLOAT *b){
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   BLASLONG i, j;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   IFLOAT *aoffset;
    // OpenBLAS✔️✔️:   IFLOAT *aoffset1, *aoffset2, *aoffset3, *aoffset4;
    // OpenBLAS✔️✔️:   IFLOAT *aoffset5, *aoffset6, *aoffset7, *aoffset8;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   IFLOAT *boffset,  *boffset1, *boffset2, *boffset3, *boffset4;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   IFLOAT ctemp01, ctemp02, ctemp03, ctemp04;
    // OpenBLAS✔️✔️:   IFLOAT ctemp05, ctemp06, ctemp07, ctemp08;
    // OpenBLAS✔️✔️:   IFLOAT ctemp09, ctemp10, ctemp11, ctemp12;
    // OpenBLAS✔️✔️:   IFLOAT ctemp13, ctemp14, ctemp15, ctemp16;
    // OpenBLAS✔️✔️:   IFLOAT ctemp17, ctemp18, ctemp19, ctemp20;
    // OpenBLAS✔️✔️:   IFLOAT ctemp21, ctemp22, ctemp23, ctemp24;
    // OpenBLAS✔️✔️:   IFLOAT ctemp25, ctemp26, ctemp27, ctemp28;
    // OpenBLAS✔️✔️:   IFLOAT ctemp29, ctemp30, ctemp31, ctemp32;
    // OpenBLAS✔️✔️:   IFLOAT ctemp33, ctemp34, ctemp35, ctemp36;
    // OpenBLAS✔️✔️:   IFLOAT ctemp37, ctemp38, ctemp39, ctemp40;
    // OpenBLAS✔️✔️:   IFLOAT ctemp41, ctemp42, ctemp43, ctemp44;
    // OpenBLAS✔️✔️:   IFLOAT ctemp45, ctemp46, ctemp47, ctemp48;
    // OpenBLAS✔️✔️:   IFLOAT ctemp49, ctemp50, ctemp51, ctemp52;
    // OpenBLAS✔️✔️:   IFLOAT ctemp53, ctemp54, ctemp55, ctemp56;
    // OpenBLAS✔️✔️:   IFLOAT ctemp57, ctemp58, ctemp59, ctemp60;
    // OpenBLAS✔️✔️:   IFLOAT ctemp61, ctemp62, ctemp63, ctemp64;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   aoffset   = a;
    // OpenBLAS✔️✔️:   boffset   = b;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if 0
    // OpenBLAS✔️✔️:   fprintf(stderr, "M = %d N = %d\n", m, n);
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   boffset2  = b + m  * (n & ~7);
    // OpenBLAS✔️✔️:   boffset3  = b + m  * (n & ~3);
    // OpenBLAS✔️✔️:   boffset4  = b + m  * (n & ~1);
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:   j = (m >> 3);
    // OpenBLAS✔️✔️:   if (j > 0){
    // OpenBLAS✔️✔️:     do{
    // OpenBLAS✔️✔️:       aoffset1  = aoffset;
    // OpenBLAS✔️✔️:       aoffset2  = aoffset1 + lda;
    // OpenBLAS✔️✔️:       aoffset3  = aoffset2 + lda;
    // OpenBLAS✔️✔️:       aoffset4  = aoffset3 + lda;
    // OpenBLAS✔️✔️:       aoffset5  = aoffset4 + lda;
    // OpenBLAS✔️✔️:       aoffset6  = aoffset5 + lda;
    // OpenBLAS✔️✔️:       aoffset7  = aoffset6 + lda;
    // OpenBLAS✔️✔️:       aoffset8  = aoffset7 + lda;
    // OpenBLAS✔️✔️:       aoffset += 8 * lda;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       boffset1  = boffset;
    // OpenBLAS✔️✔️:       boffset  += 64;
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:       i = (n >> 3);
    let (mut j, mut p) = (0, 0);
    while j < n {
        let w = col_tile(n - j);
        for l in 0..k {
            for jj in 0..w {
                out[p] = b.get(shared, row + l, col + j + jj);
                p += 1;
            }
        }
        j += w;
    }
}
#[derive(Clone, Copy)]
struct TriKernel {
    side: Side,
    upper: bool,
    diagonal: isize,
}
fn packed_kernel(
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    a: &[f64],
    b: &[f64],
    c: &mut [f64],
    offset: usize,
    ldc: usize,
) {
    packed_product(m, n, k, alpha, a, b, c, offset, ldc, None);
}
fn packed_product(
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    a: &[f64],
    b: &[f64],
    c: &mut [f64],
    offset: usize,
    ldc: usize,
    tri: Option<TriKernel>,
) {
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
        // SAFETY: CPU/OS support is checked; all storage remains checked slices.
        unsafe {
            packed_product_native(m, n, k, alpha, a, b, c, offset, ldc, tri);
        }
        return;
    }
    packed_product_impl::<false>(m, n, k, alpha, a, b, c, offset, ldc, tri);
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn packed_product_native(
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    a: &[f64],
    b: &[f64],
    c: &mut [f64],
    offset: usize,
    ldc: usize,
    tri: Option<TriKernel>,
) {
    packed_product_impl::<true>(m, n, k, alpha, a, b, c, offset, ldc, tri);
}
#[inline(always)]
fn packed_product_impl<const NATIVE: bool>(
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    a: &[f64],
    b: &[f64],
    c: &mut [f64],
    offset: usize,
    ldc: usize,
    tri: Option<TriKernel>,
) {
    // Source: dgemm_kernel_4x8_haswell.S and dtrmm_kernel_4x8_haswell.c.
    // OpenBLAS✔️✔️: .macro KERNEL4x8_SUB
    // OpenBLAS✔️✔️: 	vmovups		-12 * SIZE(BO), %ymm1
    // OpenBLAS✔️✔️: #if defined BROADCASTKERNEL
    // OpenBLAS✔️✔️:         vbroadcastsd    -16 * SIZE(AO), %ymm0
    // OpenBLAS✔️✔️: #else
    // OpenBLAS✔️✔️: 	vmovups 	-16 * SIZE(AO), %ymm0
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm1  , %ymm4
    // OpenBLAS✔️✔️: 	vmovups		 -8 * SIZE(BO), %ymm2
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm2  , %ymm8
    // OpenBLAS✔️✔️: #if defined BROADCASTKERNEL
    // OpenBLAS✔️✔️:         vbroadcastsd    -15 * SIZE(AO), %ymm0
    // OpenBLAS✔️✔️: #else
    // OpenBLAS✔️✔️: 	vpermilpd	$ 0x05, %ymm0  , %ymm0
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm1  , %ymm5
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm2  , %ymm9
    // OpenBLAS✔️✔️: 	addq		$  8*SIZE, BO
    // OpenBLAS✔️✔️: #if defined BROADCASTKERNEL
    // OpenBLAS✔️✔️:         vbroadcastsd    -14 * SIZE(AO), %ymm0
    // OpenBLAS✔️✔️: #else
    // OpenBLAS✔️✔️: 	vpermpd		$ 0x1b, %ymm0  , %ymm0
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm1  , %ymm6
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm2  , %ymm10
    // OpenBLAS✔️✔️: 	addq		$ 4*SIZE, AO
    // OpenBLAS✔️✔️: #if defined BROADCASTKERNEL
    // OpenBLAS✔️✔️:         vbroadcastsd    -17 * SIZE(AO), %ymm0
    // OpenBLAS✔️✔️: #else
    // OpenBLAS✔️✔️: 	vpermilpd	$ 0x05, %ymm0  , %ymm0
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm1  , %ymm7
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm2  , %ymm11
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: .endm
    // OpenBLAS✔️✔️: .macro SAVE4x8
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vbroadcastsd	ALPHA, %ymm0
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm4 , %ymm4
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm5 , %ymm5
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm6 , %ymm6
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm7 , %ymm7
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm8 , %ymm8
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm9 , %ymm9
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm10, %ymm10
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm11, %ymm11
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if defined BROADCASTKERNEL
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x20 , %ymm6, %ymm4 , %ymm0
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x20 , %ymm7, %ymm5 , %ymm1
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x31 , %ymm6, %ymm4 , %ymm2
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x31 , %ymm7, %ymm5 , %ymm3
    // OpenBLAS✔️✔️:         vunpcklpd %ymm1, %ymm0, %ymm4
    // OpenBLAS✔️✔️:         vunpckhpd %ymm1, %ymm0, %ymm5
    // OpenBLAS✔️✔️:         vunpcklpd %ymm3, %ymm2, %ymm6
    // OpenBLAS✔️✔️:         vunpckhpd %ymm3, %ymm2, %ymm7
    // OpenBLAS✔️✔️: #else
    // OpenBLAS✔️✔️: 	vpermilpd $ 0x05 , %ymm5, %ymm5
    // OpenBLAS✔️✔️: 	vpermilpd $ 0x05 , %ymm7, %ymm7
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vblendpd $ 0x0a, %ymm5, %ymm4, %ymm0
    // OpenBLAS✔️✔️: 	vblendpd $ 0x05, %ymm5, %ymm4, %ymm1
    // OpenBLAS✔️✔️: 	vblendpd $ 0x0a, %ymm7, %ymm6, %ymm2
    // OpenBLAS✔️✔️: 	vblendpd $ 0x05, %ymm7, %ymm6, %ymm3
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vperm2f128 $ 0x01 , %ymm2, %ymm2 , %ymm2
    // OpenBLAS✔️✔️: 	vperm2f128 $ 0x01 , %ymm3, %ymm3 , %ymm3
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm0, %ymm2 , %ymm4
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm1, %ymm3 , %ymm5
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm2, %ymm0 , %ymm6
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm3, %ymm1 , %ymm7
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:         leaq    (CO1, LDC, 2), %rax
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if !defined(TRMMKERNEL)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vaddpd 	                (CO1), %ymm4, %ymm4
    // OpenBLAS✔️✔️: 	vaddpd 	           (CO1, LDC), %ymm5, %ymm5
    // OpenBLAS✔️✔️: 	vaddpd 	               (%rax), %ymm6, %ymm6
    // OpenBLAS✔️✔️: 	vaddpd 	          (%rax, LDC), %ymm7, %ymm7
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmovups	%ymm4 ,  	(CO1)
    // OpenBLAS✔️✔️: 	vmovups	%ymm5 ,  	(CO1, LDC)
    // OpenBLAS✔️✔️: 	vmovups	%ymm6 ,  	(%rax)
    // OpenBLAS✔️✔️: 	vmovups	%ymm7 ,  	(%rax, LDC)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	prefetcht0	56(CO1)
    // OpenBLAS✔️✔️: 	prefetcht0	56(CO1,LDC)
    // OpenBLAS✔️✔️: 	prefetcht0	56(%rax)
    // OpenBLAS✔️✔️: 	prefetcht0	56(%rax,LDC)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if defined BROADCASTKERNEL
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x20 , %ymm10, %ymm8 , %ymm0
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x20 , %ymm11, %ymm9 , %ymm1
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x31 , %ymm10, %ymm8 , %ymm2
    // OpenBLAS✔️✔️:         vperm2f128 $ 0x31 , %ymm11, %ymm9 , %ymm3
    // OpenBLAS✔️✔️:         vunpcklpd %ymm1, %ymm0, %ymm4
    // OpenBLAS✔️✔️:         vunpckhpd %ymm1, %ymm0, %ymm5
    // OpenBLAS✔️✔️:         vunpcklpd %ymm3, %ymm2, %ymm6
    // OpenBLAS✔️✔️:         vunpckhpd %ymm3, %ymm2, %ymm7
    // OpenBLAS✔️✔️: #else
    // OpenBLAS✔️✔️: 	vpermilpd $ 0x05 , %ymm9 , %ymm9
    // OpenBLAS✔️✔️: 	vpermilpd $ 0x05 , %ymm11, %ymm11
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vblendpd $ 0x0a, %ymm9 , %ymm8 , %ymm0
    // OpenBLAS✔️✔️: 	vblendpd $ 0x05, %ymm9 , %ymm8 , %ymm1
    // OpenBLAS✔️✔️: 	vblendpd $ 0x0a, %ymm11, %ymm10, %ymm2
    // OpenBLAS✔️✔️: 	vblendpd $ 0x05, %ymm11, %ymm10, %ymm3
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vperm2f128 $ 0x01 , %ymm2, %ymm2 , %ymm2
    // OpenBLAS✔️✔️: 	vperm2f128 $ 0x01 , %ymm3, %ymm3 , %ymm3
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm0, %ymm2 , %ymm4
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm1, %ymm3 , %ymm5
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm2, %ymm0 , %ymm6
    // OpenBLAS✔️✔️: 	vblendpd $ 0x03, %ymm3, %ymm1 , %ymm7
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	leaq	(%rax, LDC, 2), %rax
    // OpenBLAS✔️✔️: 	leaq	(%rax, LDC, 2), %rbp
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if !defined(TRMMKERNEL)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vaddpd 	                (%rax), %ymm4, %ymm4
    // OpenBLAS✔️✔️: 	vaddpd 	           (%rax, LDC), %ymm5, %ymm5
    // OpenBLAS✔️✔️: 	vaddpd 	                (%rbp), %ymm6, %ymm6
    // OpenBLAS✔️✔️: 	vaddpd 	           (%rbp, LDC), %ymm7, %ymm7
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmovups	%ymm4 ,  	(%rax)
    // OpenBLAS✔️✔️: 	vmovups	%ymm5 ,  	(%rax, LDC)
    // OpenBLAS✔️✔️: 	vmovups	%ymm6 ,  	(%rbp)
    // OpenBLAS✔️✔️: 	vmovups	%ymm7 ,  	(%rbp, LDC)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	prefetcht0	56(%rax)
    // OpenBLAS✔️✔️: 	prefetcht0	56(%rax,LDC)
    // OpenBLAS✔️✔️: 	prefetcht0	56(%rbp)
    // OpenBLAS✔️✔️: 	prefetcht0	56(%rbp,LDC)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	addq	$ 4*SIZE, CO1
    // OpenBLAS✔️✔️: .endm
    // OpenBLAS✔️✔️: .macro KERNEL4x1
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vbroadcastsd	-12 * SIZE(BO), %ymm0
    // OpenBLAS✔️✔️: 	vbroadcastsd	-11 * SIZE(BO), %ymm1
    // OpenBLAS✔️✔️: 	vbroadcastsd	-10 * SIZE(BO), %ymm2
    // OpenBLAS✔️✔️: 	vbroadcastsd	-9  * SIZE(BO), %ymm3
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vfmadd231pd  	-16 * SIZE(AO) ,%ymm0  , %ymm4
    // OpenBLAS✔️✔️: 	vfmadd231pd  	-12 * SIZE(AO) ,%ymm1  , %ymm5
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vbroadcastsd	-8  * SIZE(BO), %ymm0
    // OpenBLAS✔️✔️: 	vbroadcastsd	-7  * SIZE(BO), %ymm1
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vfmadd231pd  	-8  * SIZE(AO) ,%ymm2  , %ymm6
    // OpenBLAS✔️✔️: 	vfmadd231pd  	-4  * SIZE(AO) ,%ymm3  , %ymm7
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vbroadcastsd	-6  * SIZE(BO), %ymm2
    // OpenBLAS✔️✔️: 	vbroadcastsd	-5  * SIZE(BO), %ymm3
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vfmadd231pd  	 0  * SIZE(AO) ,%ymm0  , %ymm4
    // OpenBLAS✔️✔️: 	vfmadd231pd  	 4  * SIZE(AO) ,%ymm1  , %ymm5
    // OpenBLAS✔️✔️: 	vfmadd231pd  	 8  * SIZE(AO) ,%ymm2  , %ymm6
    // OpenBLAS✔️✔️: 	vfmadd231pd  	 12 * SIZE(AO) ,%ymm3  , %ymm7
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	addq		$ 8 *SIZE, BO
    // OpenBLAS✔️✔️: 	addq		$ 32*SIZE, AO
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: .endm
    // OpenBLAS✔️✔️: .macro KERNEL4x1_SUB
    // OpenBLAS✔️✔️: 	vbroadcastsd	-12 * SIZE(BO), %ymm2
    // OpenBLAS✔️✔️: 	vmovups 	-16 * SIZE(AO), %ymm0
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm2  , %ymm4
    // OpenBLAS✔️✔️: 	addq		$ 1*SIZE, BO
    // OpenBLAS✔️✔️: 	addq		$ 4*SIZE, AO
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: .endm
    // OpenBLAS✔️✔️: .macro SAVE4x1
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vbroadcastsd	ALPHA, %ymm0
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vaddpd	%ymm4,%ymm5, %ymm4
    // OpenBLAS✔️✔️: 	vaddpd	%ymm6,%ymm7, %ymm6
    // OpenBLAS✔️✔️: 	vaddpd	%ymm4,%ymm6, %ymm4
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmulpd	%ymm0 , %ymm4 , %ymm4
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if !defined(TRMMKERNEL)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vaddpd 	                (CO1)     , %ymm4, %ymm4
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmovups	%ymm4 ,  	(CO1)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	addq	$ 4*SIZE, CO1
    // OpenBLAS✔️✔️: .endm
    // OpenBLAS✔️✔️: .macro KERNEL2x2_SUB
    // OpenBLAS✔️✔️: 	vmovddup	-12 * SIZE(BO), %xmm2
    // OpenBLAS✔️✔️: 	vmovups 	-16 * SIZE(AO), %xmm0
    // OpenBLAS✔️✔️: 	vmovddup	-11 * SIZE(BO), %xmm3
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%xmm0 ,%xmm2  , %xmm4
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%xmm0 ,%xmm3  , %xmm6
    // OpenBLAS✔️✔️: 	addq		$ 2*SIZE, BO
    // OpenBLAS✔️✔️: 	addq		$ 2*SIZE, AO
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: .endm
    // OpenBLAS✔️✔️: .macro SAVE2x2
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmovddup	ALPHA, %xmm0
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmulpd	%xmm0 , %xmm4 , %xmm4
    // OpenBLAS✔️✔️: 	vmulpd	%xmm0 , %xmm6 , %xmm6
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #if !defined(TRMMKERNEL)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vaddpd 	                (CO1)     , %xmm4, %xmm4
    // OpenBLAS✔️✔️: 	vaddpd 	                (CO1, LDC), %xmm6, %xmm6
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: #endif
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	vmovups	%xmm4 ,  	(CO1)
    // OpenBLAS✔️✔️: 	vmovups	%xmm6 ,  	(CO1, LDC)
    // OpenBLAS✔️✔️:
    // OpenBLAS✔️✔️: 	addq	$ 2*SIZE, CO1
    // OpenBLAS✔️✔️: .endm

    // Haswell triangular4x8 uses its explicit assembly; smaller tiles use
    // the C recurrence (separate multiply/add in the pinned binary).
    // OpenBLAS✔️✔️: 	        dtrmm_kernel_4x8( temp, &alpha , ptrba, ptrbb, C0, C1, C2, C3, C4, C5, C6, C7);
    // OpenBLAS✔️✔️: 			res0_0 += a0*b0;
    // OpenBLAS✔️✔️: 		res0_0 *= alpha;
    // OpenBLAS✔️✔️: 		C0[0] = res0_0;
    // Same packed4x8/2/1 tiles and k-FMA dependency graph on all targets.
    // A4x1 GEMM splits complete8-k groups across four registers; its tail
    // accumulates into register0 before the paired SAVE reduction.
    let mut j = 0;
    while j < n {
        let w = col_tile(n - j);
        let mut i = 0;
        while i < m {
            let h = row_tile(m - i);
            let mut begin = 0;
            let mut end = k;
            if let Some(t) = tri {
                match (t.side, t.upper) {
                    (Side::Left, true) => begin = (t.diagonal + i as isize) as usize,
                    (Side::Left, false) => end = (t.diagonal + i as isize + h as isize) as usize,
                    (Side::Right, true) => end = (t.diagonal + j as isize + w as isize) as usize,
                    (Side::Right, false) => begin = (t.diagonal + j as isize) as usize,
                }
            }
            #[cfg(target_arch = "x86_64")]
            if NATIVE && h == 4 && (tri.is_none() || w == 8) {
                // SAFETY: paired AVX2/FMA entry, packed dimensions and output
                // extents were validated before dispatch; complete four-row tiles.
                unsafe {
                    match w {
                        8 => packed_four_rows::<8>(
                            k,
                            alpha,
                            &a[i * k..],
                            &b[j * k..],
                            c,
                            offset + i + j * ldc,
                            ldc,
                            begin,
                            end,
                            tri.is_some(),
                        ),
                        4 => packed_four_rows::<4>(
                            k,
                            alpha,
                            &a[i * k..],
                            &b[j * k..],
                            c,
                            offset + i + j * ldc,
                            ldc,
                            begin,
                            end,
                            false,
                        ),
                        2 => packed_four_rows::<2>(
                            k,
                            alpha,
                            &a[i * k..],
                            &b[j * k..],
                            c,
                            offset + i + j * ldc,
                            ldc,
                            begin,
                            end,
                            false,
                        ),
                        1 => packed_four_rows::<1>(
                            k,
                            alpha,
                            &a[i * k..],
                            &b[j * k..],
                            c,
                            offset + i + j * ldc,
                            ldc,
                            begin,
                            end,
                            false,
                        ),
                        _ => unreachable!("source tile width"),
                    }
                }
                i += h;
                continue;
            }
            let mut sums = [[[0.0_f64; 4]; 4]; 8];
            let split = tri.is_none() && h == 4 && w == 1;
            let bulk = if split { end & !7 } else { begin };
            for l in begin..bulk {
                for ii in 0..h {
                    sums[0][l & 3][ii] =
                        a[i * k + l * h + ii].mul_add(b[j * k + l], sums[0][l & 3][ii]);
                }
            }
            for l in bulk..end {
                for jj in 0..w {
                    for ii in 0..h {
                        let av = a[i * k + l * h + ii];
                        let bv = b[j * k + l * w + jj];
                        sums[jj][0][ii] = if tri.is_none() || (h == 4 && w == 8) {
                            av.mul_add(bv, sums[jj][0][ii])
                        } else {
                            sums[jj][0][ii] + av * bv
                        };
                    }
                }
            }
            for jj in 0..w {
                for ii in 0..h {
                    let sum = if split {
                        (sums[jj][0][ii] + sums[jj][1][ii]) + (sums[jj][2][ii] + sums[jj][3][ii])
                    } else {
                        sums[jj][0][ii]
                    };
                    let ci = offset + i + ii + (j + jj) * ldc;
                    let product = alpha * sum;
                    c[ci] = if tri.is_some() {
                        product
                    } else {
                        c[ci] + product
                    };
                }
            }
            i += h;
        }
        j += w;
    }
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn packed_four_rows<const W: usize>(
    _k: usize,
    alpha: f64,
    a: &[f64],
    b: &[f64],
    c: &mut [f64],
    offset: usize,
    ldc: usize,
    begin: usize,
    end: usize,
    overwrite: bool,
) {
    // Haswell KERNEL4x8/4x4/4x2 keep increasing-k FMAs in each output lane.
    // OpenBLAS✔️✔️: 	vfmadd231pd  	%ymm0 ,%ymm1  , %ymm4
    // SAVE4x1 folds the four independent k accumulators before scaling:
    // OpenBLAS✔️✔️: 	vaddpd	%ymm4,%ymm5, %ymm4
    // OpenBLAS✔️✔️: 	vaddpd	%ymm6,%ymm7, %ymm6
    // OpenBLAS✔️✔️: 	vaddpd	%ymm4,%ymm6, %ymm4
    // SAVE uses vmulpd followed by vaddpd, never fused with existing C.
    use core::arch::x86_64::*;
    // SAFETY: caller validates CPU features, full four-row packed tile and
    // all source/output extents; const W is1,2,4,8. Each output is independent.
    unsafe {
        let mut accum = [_mm256_setzero_pd(); W];
        if W == 1 {
            let mut lanes = [_mm256_setzero_pd(); 4];
            let bulk = end & !7;
            for l in begin..bulk {
                lanes[l & 3] = _mm256_fmadd_pd(
                    _mm256_loadu_pd(a.as_ptr().add(l * 4)),
                    _mm256_set1_pd(b[l]),
                    lanes[l & 3],
                );
            }
            for l in bulk..end {
                lanes[0] = _mm256_fmadd_pd(
                    _mm256_loadu_pd(a.as_ptr().add(l * 4)),
                    _mm256_set1_pd(b[l]),
                    lanes[0],
                );
            }
            accum[0] = _mm256_add_pd(
                _mm256_add_pd(lanes[0], lanes[1]),
                _mm256_add_pd(lanes[2], lanes[3]),
            );
        } else {
            for l in begin..end {
                let av = _mm256_loadu_pd(a.as_ptr().add(l * 4));
                for j in 0..W {
                    accum[j] = _mm256_fmadd_pd(av, _mm256_set1_pd(b[l * W + j]), accum[j]);
                }
            }
        }
        let scale = _mm256_set1_pd(alpha);
        for j in 0..W {
            let out = c.as_mut_ptr().add(offset + j * ldc);
            let product = _mm256_mul_pd(scale, accum[j]);
            let result = if overwrite {
                product
            } else {
                _mm256_add_pd(_mm256_loadu_pd(out), product)
            };
            _mm256_storeu_pd(out, result);
        }
    }
}
fn gemm_inner(
    ta: Transpose,
    tb: Transpose,
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    a: Matrix<'_>,
    b: Matrix<'_>,
    beta: f64,
    c: &mut [f64],
    offset: usize,
    ldc: usize,
) -> Result<(), Blas3Error> {
    // OpenBLAS❗✔️: {
    // OpenBLAS❗✔️: 	double MNK = (double) M * (double) N * (double) K;
    // OpenBLAS❗✔️: 	if (MNK > 100.0*100.0*100.0)  // disable for big size matrix
    // OpenBLAS❗✔️: 		return 0;
    // OpenBLAS❗✔️: 	if (transa && !transb) {
    // OpenBLAS❗✔️: 		/* TN kernel perform not good when:
    // OpenBLAS❗✔️: 		 * 1. C matrix is too big
    // OpenBLAS❗✔️: 		 * 2. K is too small
    // OpenBLAS❗✔️: 		 */
    // OpenBLAS❗✔️: 		if (M * N > 1200 || K < 32)
    // OpenBLAS❗✔️: 			return 0;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️: 	return 1;
    // OpenBLAS❗✔️: }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if defined(GEMM_GEMV_FORWARD) && !defined(GEMM3M) && !defined(COMPLEX) && HFLOAT16_GEMM_GEMV_FORWARD && BFLOAT16_GEMM_GEMV_FORWARD
    // OpenBLAS❗✔️: #if defined(ARCH_ARM64)
    // OpenBLAS❗✔️:   // The gemv kernels in arm64/{gemv_n.S,gemv_n_sve.c,gemv_t.S,gemv_t_sve.c}
    // OpenBLAS❗✔️:   // perform poorly in certain circumstances. We use the following boolean
    // OpenBLAS❗✔️:   // variable along with the gemv argument values to avoid these inefficient
    // OpenBLAS❗✔️:   // gemv cases, see github issue#4951.
    // OpenBLAS❗✔️:   bool have_tuned_gemv = false;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:   bool have_tuned_gemv = true;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:   // Check if we can convert GEMM -> GEMV
    // OpenBLAS❗✔️:   if (args.k != 0) {
    // OpenBLAS❗✔️:     if (args.n == 1) {
    // OpenBLAS❗✔️:       blasint inc_x = 1;
    // OpenBLAS❗✔️:       blasint inc_y = 1;
    // OpenBLAS❗✔️:       // These were passed in as blasint, but the struct translates them to blaslong
    // OpenBLAS❗✔️:       blasint m = args.m;
    // OpenBLAS❗✔️:       blasint n = args.k;
    // OpenBLAS❗✔️:       blasint lda = args.lda;
    // OpenBLAS❗✔️:       // Create new transpose parameters
    // OpenBLAS❗✔️:       char NT = 'N';
    // OpenBLAS❗✔️:       if (transa & 1) {
    // OpenBLAS❗✔️:         NT = 'T';
    // OpenBLAS❗✔️:         m = args.k;
    // OpenBLAS❗✔️:         n = args.m;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:       if (transb & 1) {
    // OpenBLAS❗✔️:         inc_x = args.ldb;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:       bool is_efficient_gemv = have_tuned_gemv || ((NT == 'N') || (NT == 'T' && inc_x == 1));
    // OpenBLAS❗✔️:       if (is_efficient_gemv) {
    // OpenBLAS❗✔️:         GEMV(&NT, &m, &n, args.alpha, args.a, &lda, args.b, &inc_x, args.beta, args.c, &inc_y);
    // OpenBLAS❗✔️:         return;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:     if (args.m == 1) {
    // OpenBLAS❗✔️:       blasint inc_x = args.lda;
    // OpenBLAS❗✔️:       blasint inc_y = args.ldc;
    // OpenBLAS❗✔️:       // These were passed in as blasint, but the struct translates them to blaslong
    // OpenBLAS❗✔️:       blasint m = args.k;
    // OpenBLAS❗✔️:       blasint n = args.n;
    // OpenBLAS❗✔️:       blasint ldb = args.ldb;
    // OpenBLAS❗✔️:       // Create new transpose parameters
    // OpenBLAS❗✔️:       char NT = 'T';
    // OpenBLAS❗✔️:       if (transa & 1) {
    // OpenBLAS❗✔️:         inc_x = 1;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:       if (transb & 1) {
    // OpenBLAS❗✔️:         NT = 'N';
    // OpenBLAS❗✔️:         m = args.n;
    // OpenBLAS❗✔️:         n = args.k;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:       bool is_efficient_gemv = have_tuned_gemv || ((NT == 'N' && inc_y == 1) || (NT == 'T' && inc_x == 1));
    // OpenBLAS❗✔️:       if (is_efficient_gemv) {
    // OpenBLAS❗✔️:         GEMV(&NT, &m, &n, args.alpha, args.b, &ldb, args.a, &inc_x, args.beta, args.c, &inc_y);
    // OpenBLAS❗✔️:         return;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   IDEBUG_START;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   FUNCTION_PROFILE_START();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if USE_SMALL_MATRIX_OPT
    // OpenBLAS❗✔️: #if !defined(COMPLEX)
    // OpenBLAS❗✔️:   if(GEMM_SMALL_MATRIX_PERMIT(transa, transb, args.m, args.n, args.k, *(FLOAT *)(args.alpha), *(FLOAT *)(args.beta))){
    // OpenBLAS❗✔️: 	  if(*(FLOAT *)(args.beta) == 0.0){
    // OpenBLAS❗✔️: 		(GEMM_SMALL_KERNEL_B0((transb << 2) | transa))(args.m, args.n, args.k, args.a, args.lda, *(FLOAT *)(args.alpha), args.b, args.ldb, args.c, args.ldc);
    // OpenBLAS❗✔️: 	  }else{
    // OpenBLAS❗✔️: 		(GEMM_SMALL_KERNEL((transb << 2) | transa))(args.m, args.n, args.k, args.a, args.lda, *(FLOAT *)(args.alpha), args.b, args.ldb, *(FLOAT *)(args.beta), args.c, args.ldc);
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:   if (range_n) {
    // OpenBLAS❗✔️:     n_from = *(((BLASLONG *)range_n) + 0);
    // OpenBLAS❗✔️:     n_to   = *(((BLASLONG *)range_n) + 1);
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (beta) {
    // OpenBLAS❗✔️: #if !defined(XDOUBLE) || !defined(QUAD_PRECISION)
    // OpenBLAS❗✔️: #ifndef COMPLEX
    // OpenBLAS❗✔️:     if (beta[0] != ONE
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     if ((beta[0] != ONE) || (beta[1] != ZERO)
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     if (((beta[0].x[1] != 0x3fff000000000000UL) || beta[0].x[0] != 0)
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 	&&(((beta[1].x[0] | beta[1].x[1]) << 1) != 0)
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	) {
    // OpenBLAS❗✔️: #if defined(XDOUBLE) && defined(QUAD_PRECISION)
    // OpenBLAS❗✔️: 	  xidouble xbeta;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  qtox(&xbeta, beta);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	  BETA_OPERATION(m_from, m_to, n_from, n_to, beta, c, ldc);
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if ((k == 0) || (alpha == NULL)) return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if !defined(XDOUBLE) || !defined(QUAD_PRECISION)
    // OpenBLAS❗✔️:   if ( alpha[0] == ZERO
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️:       && alpha[1] == ZERO
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	 ) return 0;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:   if (((alpha[0].x[0] | alpha[0].x[1]
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️:        | alpha[1].x[0] | alpha[1].x[1]
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:        ) << 1) == 0) return 0;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if defined(XDOUBLE)  && defined(QUAD_PRECISION)
    // OpenBLAS❗✔️:   qtox(&xalpha, alpha);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   l2size = GEMM_P * GEMM_Q;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if 0
    // OpenBLAS❗✔️:   fprintf(stderr, "GEMM(Single): M_from : %ld  M_to : %ld  N_from : %ld  N_to : %ld  k : %ld\n", m_from, m_to, n_from, n_to, k);
    // OpenBLAS❗✔️:   fprintf(stderr, "GEMM(Single):: P = %4ld  Q = %4ld  R = %4ld\n", (BLASLONG)GEMM_P, (BLASLONG)GEMM_Q, (BLASLONG)GEMM_R);
    // OpenBLAS❗✔️: 	//  fprintf(stderr, "GEMM: SA .. %p  SB .. %p\n", sa, sb);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	//  fprintf(stderr, "A = %p  B = %p  C = %p\n\tlda = %ld  ldb = %ld ldc = %ld\n", a, b, c, lda, ldb, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifdef TIMING
    // OpenBLAS❗✔️:   innercost = 0;
    // OpenBLAS❗✔️:   outercost = 0;
    // OpenBLAS❗✔️:   kernelcost = 0;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   for(js = n_from; js < n_to; js += GEMM_R){
    // OpenBLAS❗✔️:     if (openblas_cancel_poll(cancel_slot, cancel_gen)) return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     min_j = n_to - js;
    // OpenBLAS❗✔️:     if (min_j > GEMM_R) min_j = GEMM_R;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = 0; ls < k; ls += min_l){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (openblas_cancel_poll(cancel_slot, cancel_gen)) return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       min_l = k - ls;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (min_l >= GEMM_Q * 2) {
    // OpenBLAS❗✔️: 	// gemm_p = GEMM_P;
    // OpenBLAS❗✔️: 	min_l  = GEMM_Q;
    // OpenBLAS❗✔️:       } else {
    // OpenBLAS❗✔️: 	if (min_l > GEMM_Q) {
    // OpenBLAS❗✔️: 	  min_l = ((min_l / 2 + GEMM_UNROLL_M - 1)/GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️: 	gemm_p = ((l2size / min_l + GEMM_UNROLL_M - 1)/GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	while (gemm_p * min_l > l2size) gemm_p -= GEMM_UNROLL_M;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       BLASLONG pad_min_l = min_l;
    // OpenBLAS❗✔️: #if defined(BFLOAT16)
    // OpenBLAS❗✔️:     pad_min_l = (min_l + BFLOAT16_ALIGN_K - 1) & ~(BFLOAT16_ALIGN_K - 1);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       /* First, we have to move data A to L2 cache */
    // OpenBLAS❗✔️:       min_i = m_to - m_from;
    // OpenBLAS❗✔️:       l1stride = 1;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (min_i >= GEMM_P * 2) {
    // OpenBLAS❗✔️: 	min_i = GEMM_P;
    // OpenBLAS❗✔️:       } else {
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) {
    // OpenBLAS❗✔️: 	  min_i = ((min_i / 2 + GEMM_UNROLL_M - 1)/GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	} else {
    // OpenBLAS❗✔️: 	  l1stride = 0;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       ICOPY_OPERATION(min_l, min_i, a, lda, ls, m_from, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if defined(FUSED_GEMM) && !defined(TIMING)
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       FUSED_KERNEL_OPERATION(min_i, min_j, min_l, alpha,
    // OpenBLAS❗✔️: 			     sa, sb, b, ldb, c, ldc, m_from, js, ls);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️: 	if (openblas_cancel_poll(cancel_slot, cancel_gen)) return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:         if (min_jj >= 3*GEMM_UNROLL_N) min_jj = 3*GEMM_UNROLL_N;
    // OpenBLAS❗✔️:         else
    // OpenBLAS❗✔️: /*
    // OpenBLAS❗✔️: 		if (min_jj >= 2*GEMM_UNROLL_N) min_jj = 2*GEMM_UNROLL_N;
    // OpenBLAS❗✔️:         	else
    // OpenBLAS❗✔️: */
    // OpenBLAS❗✔️:           		if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	OCOPY_OPERATION(min_l, min_jj, b, ldb, ls, jjs,
    // OpenBLAS❗✔️: 			sb + pad_min_l * (jjs - js) * COMPSIZE * l1stride);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(outercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if !defined(XDOUBLE)  || !defined(QUAD_PRECISION)
    // OpenBLAS❗✔️: 	KERNEL_OPERATION(min_i, min_jj, min_l, alpha,
    // OpenBLAS❗✔️: 			 sa, sb + pad_min_l * (jjs - js)  * COMPSIZE * l1stride, c, ldc, m_from, jjs);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	KERNEL_OPERATION(min_i, min_jj, min_l, (void *)&xalpha,
    // OpenBLAS❗✔️: 			 sa, sb + pad_min_l * (jjs - js)  * COMPSIZE * l1stride, c, ldc, m_from, jjs);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(kernelcost);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = m_from + min_i; is < m_to; is += min_i){
    // OpenBLAS❗✔️: 	if (openblas_cancel_poll(cancel_slot, cancel_gen)) return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	min_i = m_to - is;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (min_i >= GEMM_P * 2) {
    // OpenBLAS❗✔️: 	  min_i = GEMM_P;
    // OpenBLAS❗✔️: 	} else
    // OpenBLAS❗✔️: 	  if (min_i > GEMM_P) {
    // OpenBLAS❗✔️: 	    min_i = ((min_i / 2 + GEMM_UNROLL_M - 1)/GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	ICOPY_OPERATION(min_l, min_i, a, lda, ls, is, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if !defined(XDOUBLE)  || !defined(QUAD_PRECISION)
    // OpenBLAS❗✔️: 	KERNEL_OPERATION(min_i, min_j, min_l, alpha, sa, sb, c, ldc, is, js);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	KERNEL_OPERATION(min_i, min_j, min_l, (void *)&xalpha, sa, sb, c, ldc, is, js);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    if m == 0 || n == 0 {
        leading(
            "DGEMM",
            if ta == Transpose::NoTrans { m } else { k },
            a.ld,
            8,
        )?;
        leading(
            "DGEMM",
            if tb == Transpose::NoTrans { k } else { n },
            b.ld,
            10,
        )?;
        leading("DGEMM", m, ldc, 13)?;
        return Ok(());
    }
    op_storage("DGEMM", "A", m, k, a, c.len(), 8)?;
    op_storage("DGEMM", "B", k, n, b, c.len(), 10)?;
    storage("DGEMM", "C", m, n, ldc, offset, c.len(), 13)?;
    independent(m, k, a, m, n, offset, ldc, "DGEMM", 7)?;
    independent(k, n, b, m, n, offset, ldc, "DGEMM", 9)?;
    if m == 0 || n == 0 {
        return Ok(());
    }
    // The pinned Haswell generic/gemm_small_matrix_permit.c returns0:
    // OpenBLAS✔️✔️: int CNAME(int transa, int transb, BLASLONG M, BLASLONG N, BLASLONG K, FLOAT alpha, FLOAT beta)
    // OpenBLAS✔️✔️: {
    // OpenBLAS✔️✔️: 	return 0;
    // No SkylakeX small-matrix or GEMM-to-GEMV dispatch is used.
    scale(m, n, beta, c, offset, ldc);
    if k == 0 || alpha == 0. {
        return Ok(());
    }
    let mut sa = vec![0.; m.min(P) * k.min(Q)];
    let mut sb = vec![0.; k.min(Q) * if m > P { n.min(R) } else { n.min(24) }];
    for js in (0..n).step_by(R) {
        let nj = (n - js).min(R);
        let mut ls = 0;
        while ls < k {
            let remaining = k - ls;
            let kl = if remaining >= Q * 2 {
                Q
            } else if remaining > Q {
                (remaining / 2).div_ceil(4) * 4
            } else {
                remaining
            };
            let mi = panel_size(m, 4);
            let keep_b = m > P;
            pack_a(mi, kl, a, c, 0, ls, &mut sa[..mi * kl]);
            let mut j = 0;
            while j < nj {
                let w = driver_columns(nj - j);
                let bp = if keep_b { j * kl } else { 0 };
                pack_b(kl, w, b, c, ls, js + j, &mut sb[bp..bp + kl * w]);
                packed_kernel(
                    mi,
                    w,
                    kl,
                    alpha,
                    &sa[..mi * kl],
                    &sb[bp..bp + kl * w],
                    c,
                    offset + (js + j) * ldc,
                    ldc,
                );
                j += w;
            }
            let mut i = mi;
            while i < m {
                let h = panel_size(m - i, 4);
                pack_a(h, kl, a, c, i, ls, &mut sa[..h * kl]);
                packed_kernel(
                    h,
                    nj,
                    kl,
                    alpha,
                    &sa[..h * kl],
                    &sb[..nj * kl],
                    c,
                    offset + i + js * ldc,
                    ldc,
                );
                i += h;
            }
            ls += kl;
        }
    }
    Ok(())
}
#[allow(clippy::too_many_arguments)]
pub(super) fn gemm(
    ta: Transpose,
    tb: Transpose,
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    a: &[f64],
    lda: usize,
    b: &[f64],
    ldb: usize,
    beta: f64,
    c: &mut [f64],
    ldc: usize,
) -> Result<(), Blas3Error> {
    gemm_inner(
        ta,
        tb,
        m,
        n,
        k,
        alpha,
        Matrix {
            separate: Some(a),
            offset: 0,
            ld: lda,
            trans: ta,
        },
        Matrix {
            separate: Some(b),
            offset: 0,
            ld: ldb,
            trans: tb,
        },
        beta,
        c,
        0,
        ldc,
    )
}
#[allow(clippy::too_many_arguments)]
pub(super) fn gemm_within(
    ta: Transpose,
    tb: Transpose,
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    data: &mut [f64],
    a_offset: usize,
    lda: usize,
    b_offset: usize,
    ldb: usize,
    beta: f64,
    c_offset: usize,
    ldc: usize,
) -> Result<(), Blas3Error> {
    gemm_inner(
        ta,
        tb,
        m,
        n,
        k,
        alpha,
        Matrix {
            separate: None,
            offset: a_offset,
            ld: lda,
            trans: ta,
        },
        Matrix {
            separate: None,
            offset: b_offset,
            ld: ldb,
            trans: tb,
        },
        beta,
        data,
        c_offset,
        ldc,
    )
}

#[allow(clippy::too_many_arguments)]
pub(super) fn gemm_into_within(
    ta: Transpose,
    tb: Transpose,
    m: usize,
    n: usize,
    k: usize,
    alpha: f64,
    data: &mut [f64],
    a: MatrixSource<'_>,
    lda: usize,
    b: MatrixSource<'_>,
    ldb: usize,
    beta: f64,
    c_offset: usize,
    ldc: usize,
) -> Result<(), Blas3Error> {
    gemm_inner(
        ta,
        tb,
        m,
        n,
        k,
        alpha,
        a.matrix(lda, ta),
        b.matrix(ldb, tb),
        beta,
        data,
        c_offset,
        ldc,
    )
}

fn syr_kernel(
    mut m: usize,
    mut n: usize,
    k: usize,
    alpha: f64,
    mut a: &[f64],
    mut b: &[f64],
    c: &mut [f64],
    mut ci: usize,
    ldc: usize,
    mut offset: isize,
    flag: bool,
) {
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	   FLOAT *a, FLOAT *b, FLOAT *c, BLASLONG ldc, BLASLONG offset, int flag){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   BLASLONG i, j;
    // OpenBLAS❗✔️:   BLASLONG loop;
    // OpenBLAS❗✔️:   FLOAT subbuffer[GEMM_UNROLL_MN * GEMM_UNROLL_MN * COMPSIZE];
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (m + offset < 0) {
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(m, n, k,
    // OpenBLAS❗✔️: 		alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		a, b, c, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (n < offset) {
    // OpenBLAS❗✔️: #ifdef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(m, n, k,
    // OpenBLAS❗✔️: 		alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		a, b, c, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (offset > 0) {
    // OpenBLAS❗✔️: #ifdef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(m, offset, k,
    // OpenBLAS❗✔️: 		alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		a, b, c, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     b += offset * k   * COMPSIZE;
    // OpenBLAS❗✔️:     c += offset * ldc * COMPSIZE;
    // OpenBLAS❗✔️:     n -= offset;
    // OpenBLAS❗✔️:     offset = 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     if (n <= 0) return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (n > m + offset) {
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:       GEMM_KERNEL_N(m, n - m - offset, k,
    // OpenBLAS❗✔️: 		  alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		  alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		  a,
    // OpenBLAS❗✔️: 		  b + (m + offset) * k   * COMPSIZE,
    // OpenBLAS❗✔️: 		  c + (m + offset) * ldc * COMPSIZE, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     n = m + offset;
    // OpenBLAS❗✔️:     if (n <= 0) return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (offset < 0) {
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(-offset, n, k,
    // OpenBLAS❗✔️: 		alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		a, b, c, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     a -= offset * k   * COMPSIZE;
    // OpenBLAS❗✔️:     c -= offset       * COMPSIZE;
    // OpenBLAS❗✔️:     m += offset;
    // OpenBLAS❗✔️:     offset = 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (m <= 0) return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (m > n - offset) {
    // OpenBLAS❗✔️: #ifdef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(m - n + offset, n, k,
    // OpenBLAS❗✔️: 		alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		a + (n - offset) * k * COMPSIZE,
    // OpenBLAS❗✔️: 		b,
    // OpenBLAS❗✔️: 		c + (n - offset)     * COMPSIZE, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     m = n + offset;
    // OpenBLAS❗✔️:   if (m <= 0) return 0;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   for (loop = 0; loop < n; loop += GEMM_UNROLL_MN) {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     int mm, nn;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     mm = (loop & ~(GEMM_UNROLL_MN - 1));
    // OpenBLAS❗✔️:     nn = MIN(GEMM_UNROLL_MN, n - loop);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(mm, nn, k,
    // OpenBLAS❗✔️: 		  alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		  alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		  a, b + loop * k * COMPSIZE, c + loop * ldc * COMPSIZE, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     if (flag) {
    // OpenBLAS❗✔️:       GEMM_BETA(nn, nn, 0, ZERO,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		NULL, 0, NULL, 0, subbuffer, nn);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_KERNEL_N(nn, nn, k,
    // OpenBLAS❗✔️: 		    alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    a + loop * k * COMPSIZE, b + loop * k * COMPSIZE, subbuffer, nn);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for (j = 0; j < nn; j ++) {
    // OpenBLAS❗✔️: 	for (i = 0; i <= j; i ++) {
    // OpenBLAS❗✔️: #ifndef COMPLEX
    // OpenBLAS❗✔️: 	  c[i + loop + (j + loop) * ldc] +=
    // OpenBLAS❗✔️: 	    subbuffer[i + j * nn] + subbuffer[j + i * nn];
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	  c[(i + loop + (j + loop) * ldc) * 2 + 0] +=
    // OpenBLAS❗✔️: 	    subbuffer[(i + j * nn) * 2 + 0] + subbuffer[(j + i * nn) * 2 + 0];
    // OpenBLAS❗✔️: 	  c[(i + loop + (j + loop) * ldc) * 2 + 1] +=
    // OpenBLAS❗✔️: 	    subbuffer[(i + j * nn) * 2 + 1] + subbuffer[(j + i * nn) * 2 + 1];
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       for (j = 0; j < nn; j ++) {
    // OpenBLAS❗✔️: 	for (i = j; i < nn; i ++) {
    // OpenBLAS❗✔️: #ifndef COMPLEX
    // OpenBLAS❗✔️: 	  c[i + loop + (j + loop) * ldc] +=
    // OpenBLAS❗✔️: 	    subbuffer[i + j * nn] + subbuffer[j + i * nn];
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	  c[(i + loop + (j + loop) * ldc) * 2 + 0] +=
    // OpenBLAS❗✔️: 	    subbuffer[(i + j * nn) * 2 + 0] + subbuffer[(j + i * nn) * 2 + 0];
    // OpenBLAS❗✔️: 	  c[(i + loop + (j + loop) * ldc) * 2 + 1] +=
    // OpenBLAS❗✔️: 	    subbuffer[(i + j * nn) * 2 + 1] + subbuffer[(j + i * nn) * 2 + 1];
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifdef LOWER
    // OpenBLAS❗✔️:     GEMM_KERNEL_N(m - mm - nn, nn, k,
    // OpenBLAS❗✔️: 		  alpha_r,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		  alpha_i,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		  a + (mm + nn) * k * COMPSIZE, b + loop * k * COMPSIZE,
    // OpenBLAS❗✔️: 		  c + (mm + nn + loop * ldc) * COMPSIZE, ldc);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   return 0;
    // OpenBLAS❗✔️: }
    if m as isize + offset < 0 {
        return;
    }
    if (n as isize) < offset {
        packed_kernel(m, n, k, alpha, a, b, c, ci, ldc);
        return;
    }
    if offset > 0 {
        let q = offset as usize;
        packed_kernel(m, q, k, alpha, a, b, c, ci, ldc);
        b = &b[q * k..];
        ci += q * ldc;
        n -= q;
        offset = 0;
        if n == 0 {
            return;
        }
    }
    if n as isize > m as isize + offset {
        n = (m as isize + offset) as usize;
        if n == 0 {
            return;
        }
    }
    if offset < 0 {
        let q = (-offset) as usize;
        a = &a[q * k..];
        ci += q;
        m -= q;
        offset = 0;
        if m == 0 {
            return;
        }
    }
    if m > n - offset as usize {
        packed_kernel(m - n, n, k, alpha, &a[n * k..], b, c, ci + n, ldc);
        m = n;
        if m == 0 {
            return;
        }
    }
    let mut scratch = [0_f64; 8 * 8];
    for l in (0..n).step_by(8) {
        let nn = (n - l).min(8);
        if flag {
            scratch[..nn * nn].fill(0.);
            packed_kernel(
                nn,
                nn,
                k,
                alpha,
                &a[l * k..],
                &b[l * k..],
                &mut scratch[..nn * nn],
                0,
                nn,
            );
            for j in 0..nn {
                for i in j..nn {
                    c[ci + i + l + (j + l) * ldc] += scratch[i + j * nn] + scratch[j + i * nn];
                }
            }
        }
        packed_kernel(
            m - l - nn,
            nn,
            k,
            alpha,
            &a[(l + nn) * k..],
            &b[l * k..],
            c,
            ci + l + nn + l * ldc,
            ldc,
        );
    }
}
#[allow(clippy::too_many_arguments)]
pub(super) fn syr2k_lower(
    n: usize,
    k: usize,
    alpha: f64,
    a: &[f64],
    lda: usize,
    b: &[f64],
    ldb: usize,
    beta: f64,
    c: &mut [f64],
    ldc: usize,
) -> Result<(), Blas3Error> {
    // OpenBLAS❗✔️:       ) return 0;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   for(js = n_from; js < n_to; js += GEMM_R){
    // OpenBLAS❗✔️:     min_j = n_to - js;
    // OpenBLAS❗✔️:     if (min_j > GEMM_R) min_j = GEMM_R;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:     m_start = m_from;
    // OpenBLAS❗✔️:     m_end   = js + min_j;
    // OpenBLAS❗✔️:     if (m_end > m_to) m_end = m_to;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     m_start = m_from;
    // OpenBLAS❗✔️:     m_end   = m_to;
    // OpenBLAS❗✔️:     if (m_start < js) m_start = js;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = 0; ls < k; ls += min_l){
    // OpenBLAS❗✔️:       min_l = k - ls;
    // OpenBLAS❗✔️:       if (min_l >= GEMM_Q * 2) {
    // OpenBLAS❗✔️: 	min_l = GEMM_Q;
    // OpenBLAS❗✔️:       } else
    // OpenBLAS❗✔️: 	if (min_l > GEMM_Q) {
    // OpenBLAS❗✔️: 	  min_l = (min_l + 1) / 2;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       min_i = m_end - m_start;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (min_i >= GEMM_P * 2) {
    // OpenBLAS❗✔️: 	min_i = GEMM_P;
    // OpenBLAS❗✔️:       } else
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) {
    // OpenBLAS❗✔️: 	  min_i = ((min_i / 2 + GEMM_UNROLL_MN - 1)/GEMM_UNROLL_MN) * GEMM_UNROLL_MN;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef LOWER
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (m_start >= js) {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	ICOPY_OPERATION(min_l, min_i, a, lda, ls, m_start, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	aa = sb + min_l * (m_start - js)  * COMPSIZE;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	OCOPY_OPERATION(min_l, min_i, b, ldb, ls, m_start, aa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	KERNEL_OPERATION(min_i, min_i, min_l, alpha, sa, aa, c, ldc, m_start, m_start, 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	jjs = m_start + min_i;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       } else {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	ICOPY_OPERATION(min_l, min_i, a, lda, ls, m_start, sa);
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	ICOPY_OPERATION(min_l, min_i, b, ldb, ls, is, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	KERNEL_OPERATION_C(min_i, min_j, min_l, alpha, sa, sb, c, ldc, is, js, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       aa = sb + min_l * (m_start - js) * COMPSIZE;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       ICOPY_OPERATION(min_l, min_i, a, lda, ls, m_start, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       OCOPY_OPERATION(min_l, min_i, b, ldb, ls, m_start, aa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       KERNEL_OPERATION(min_i, MIN(min_i, min_j + js - m_start), min_l, alpha,
    // OpenBLAS❗✔️: 		       sa, aa, c, ldc, m_start, m_start, 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = js; jjs < m_start; jjs += GEMM_UNROLL_MN){
    // OpenBLAS❗✔️: 	min_jj = m_start - jjs;
    // OpenBLAS❗✔️: 	if (min_jj > GEMM_UNROLL_MN) min_jj = GEMM_UNROLL_MN;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	OCOPY_OPERATION(min_l, min_jj, b, ldb, ls, jjs, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	KERNEL_OPERATION(min_i, min_jj, min_l, alpha,
    // OpenBLAS❗✔️: 			 sa, sb + min_l * (jjs - js)  * COMPSIZE, c, ldc, m_start, jjs, 1);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = m_start + min_i; is < m_end; is += min_i){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	min_i = m_end - is;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (min_i >= GEMM_P * 2) {
    // OpenBLAS❗✔️: 	  min_i = GEMM_P;
    // OpenBLAS❗✔️: 	} else
    // OpenBLAS❗✔️: 	  if (min_i > GEMM_P) {
    // OpenBLAS❗✔️: 	    min_i = ((min_i / 2 + GEMM_UNROLL_MN - 1)/GEMM_UNROLL_MN) * GEMM_UNROLL_MN;
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	aa = sb + min_l * (is - js) * COMPSIZE;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (is  < js + min_j) {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  ICOPY_OPERATION(min_l, min_i, a, lda, ls, is, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  OCOPY_OPERATION(min_l, min_i, b, ldb, ls, is, aa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  KERNEL_OPERATION(min_i, MIN(min_i, min_j - is + js), min_l, alpha,  sa, aa,  c, ldc, is, is, 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  KERNEL_OPERATION(min_i, is - js, min_l, alpha, sa, sb,  c, ldc, is, js, 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  } else {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	    ICOPY_OPERATION(min_l, min_i, a, lda, ls, is, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	    KERNEL_OPERATION(min_i, min_j, min_l, alpha, sa, sb,  c, ldc, is, js, 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       min_i = m_end - m_start;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (min_i >= GEMM_P * 2) {
    // OpenBLAS❗✔️: 	min_i = GEMM_P;
    // OpenBLAS❗✔️:       } else
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) {
    // OpenBLAS❗✔️: 	  min_i = ((min_i / 2 + GEMM_UNROLL_MN - 1)/GEMM_UNROLL_MN) * GEMM_UNROLL_MN;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       aa = sb + min_l * (m_start - js) * COMPSIZE;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       ICOPY_OPERATION(min_l, min_i, b, ldb, ls, m_start, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       OCOPY_OPERATION(min_l, min_i, a, lda, ls, m_start, aa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       KERNEL_OPERATION_C(min_i, MIN(min_i, min_j + js - m_start), min_l, alpha,
    // OpenBLAS❗✔️: 		       sa, aa, c, ldc, m_start, m_start, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = js; jjs < m_start; jjs += GEMM_UNROLL_MN){
    // OpenBLAS❗✔️: 	min_jj = m_start - jjs;
    // OpenBLAS❗✔️: 	if (min_jj > GEMM_UNROLL_MN) min_jj = GEMM_UNROLL_MN;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	OCOPY_OPERATION(min_l, min_jj, a, lda, ls, jjs, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	KERNEL_OPERATION_C(min_i, min_jj, min_l, alpha,
    // OpenBLAS❗✔️: 			 sa, sb + min_l * (jjs - js)  * COMPSIZE, c, ldc, m_start, jjs, 0);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = m_start + min_i; is < m_end; is += min_i){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	min_i = m_end - is;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (min_i >= GEMM_P * 2) {
    // OpenBLAS❗✔️: 	  min_i = GEMM_P;
    // OpenBLAS❗✔️: 	} else
    // OpenBLAS❗✔️: 	  if (min_i > GEMM_P) {
    // OpenBLAS❗✔️: 	    min_i = ((min_i / 2 + GEMM_UNROLL_MN - 1)/GEMM_UNROLL_MN) * GEMM_UNROLL_MN;
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	aa = sb + min_l * (is - js) * COMPSIZE;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (is  < js + min_j) {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  ICOPY_OPERATION(min_l, min_i, b, ldb, ls, is, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  OCOPY_OPERATION(min_l, min_i, a, lda, ls, is, aa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  KERNEL_OPERATION_C(min_i, MIN(min_i, min_j - is + js), min_l, alpha,  sa, aa,  c, ldc, is, is, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  KERNEL_OPERATION_C(min_i, is - js, min_l, alpha, sa, sb,  c, ldc, is, js, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  } else {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	    ICOPY_OPERATION(min_l, min_i, b, ldb, ls, is, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	    KERNEL_OPERATION_C(min_i, min_j, min_l, alpha, sa, sb,  c, ldc, is, js, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   return 0;
    // OpenBLAS❗✔️: }
    storage("DSYR2K", "A", n, k, lda, 0, a.len(), 7)?;
    storage("DSYR2K", "B", n, k, ldb, 0, b.len(), 9)?;
    storage("DSYR2K", "C", n, n, ldc, 0, c.len(), 12)?;
    if beta != 1. {
        for j in 0..n {
            for i in j..n {
                let ci = i + j * ldc;
                c[ci] = if beta == 0. { 0. } else { c[ci] * beta };
            }
        }
    }
    if k == 0 || alpha == 0. || n == 0 {
        return Ok(());
    }
    let mut sa = vec![0.; n.min(P) * k.min(Q)];
    let mut sb = vec![0.; k.min(Q) * n.min(n.min(R) + P)];
    for js in (0..n).step_by(R) {
        let nj = (n - js).min(R);
        let mut ls = 0;
        while ls < k {
            let remain = k - ls;
            let kl = if remain >= Q * 2 {
                Q
            } else if remain > Q {
                remain.div_ceil(2)
            } else {
                remain
            };
            for (aa, lda, bb, ldb, flag) in [(a, lda, b, ldb, true), (b, ldb, a, lda, false)] {
                let am = Matrix {
                    separate: Some(aa),
                    offset: 0,
                    ld: lda,
                    trans: Transpose::NoTrans,
                };
                let bm = Matrix {
                    separate: Some(bb),
                    offset: 0,
                    ld: ldb,
                    trans: Transpose::Trans,
                };
                let first = panel_size(n - js, 8);
                pack_a(first, kl, am, c, js, ls, &mut sa[..first * kl]);
                pack_b(kl, first, bm, c, ls, js, &mut sb[..first * kl]);
                syr_kernel(
                    first,
                    first.min(nj),
                    kl,
                    alpha,
                    &sa[..first * kl],
                    &sb[..first * kl],
                    c,
                    js + js * ldc,
                    ldc,
                    0,
                    flag,
                );
                let mut i = js + first;
                while i < n {
                    let h = panel_size(n - i, 8);
                    pack_a(h, kl, am, c, i, ls, &mut sa[..h * kl]);
                    if i < js + nj {
                        let bp = (i - js) * kl;
                        pack_b(kl, h, bm, c, ls, i, &mut sb[bp..bp + h * kl]);
                        syr_kernel(
                            h,
                            h.min(nj + js - i),
                            kl,
                            alpha,
                            &sa[..h * kl],
                            &sb[bp..bp + h * kl],
                            c,
                            i + i * ldc,
                            ldc,
                            0,
                            flag,
                        );
                        syr_kernel(
                            h,
                            i - js,
                            kl,
                            alpha,
                            &sa[..h * kl],
                            &sb,
                            c,
                            i + js * ldc,
                            ldc,
                            (i - js) as isize,
                            flag,
                        );
                    } else {
                        syr_kernel(
                            h,
                            nj,
                            kl,
                            alpha,
                            &sa[..h * kl],
                            &sb,
                            c,
                            i + js * ldc,
                            ldc,
                            (i - js) as isize,
                            flag,
                        );
                    }
                    i += h;
                }
            }
            ls += kl;
        }
    }
    Ok(())
}

#[inline]
fn triangular(
    a: Matrix<'_>,
    shared: &[f64],
    row: usize,
    col: usize,
    upper: bool,
    unit: bool,
) -> f64 {
    if (upper && row > col) || (!upper && row < col) {
        0.
    } else if unit && row == col {
        1.
    } else {
        a.get(shared, row, col)
    }
}
fn pack_tri_a(
    m: usize,
    k: usize,
    a: Matrix<'_>,
    shared: &[f64],
    row: usize,
    col: usize,
    upper: bool,
    unit: bool,
    out: &mut [f64],
) {
    // OpenBLAS❗✔️: #include "common.h"
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: int CNAME(BLASLONG m, BLASLONG n, FLOAT *a, BLASLONG lda, BLASLONG posX, BLASLONG posY, FLOAT *b){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   BLASLONG i, js, ii;
    // OpenBLAS❗✔️:   BLASLONG X;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   FLOAT *a01, *a02, *a03 ,*a04, *a05, *a06, *a07, *a08;
    // OpenBLAS❗✔️:   FLOAT *a09, *a10, *a11, *a12, *a13, *a14, *a15, *a16;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   js = (n >> 4);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (js > 0){
    // OpenBLAS❗✔️:     do {
    // OpenBLAS❗✔️:       X = posX;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (posX <= posY) {
    // OpenBLAS❗✔️: 	a01 = a + posX + (posY +  0) * lda;
    // OpenBLAS❗✔️: 	a02 = a + posX + (posY +  1) * lda;
    // OpenBLAS❗✔️: 	a03 = a + posX + (posY +  2) * lda;
    // OpenBLAS❗✔️: 	a04 = a + posX + (posY +  3) * lda;
    // OpenBLAS❗✔️: 	a05 = a + posX + (posY +  4) * lda;
    // OpenBLAS❗✔️: 	a06 = a + posX + (posY +  5) * lda;
    // OpenBLAS❗✔️: 	a07 = a + posX + (posY +  6) * lda;
    // OpenBLAS❗✔️: 	a08 = a + posX + (posY +  7) * lda;
    // OpenBLAS❗✔️: 	a09 = a + posX + (posY +  8) * lda;
    // OpenBLAS❗✔️: 	a10 = a + posX + (posY +  9) * lda;
    // OpenBLAS❗✔️: 	a11 = a + posX + (posY + 10) * lda;
    // OpenBLAS❗✔️: 	a12 = a + posX + (posY + 11) * lda;
    // OpenBLAS❗✔️: 	a13 = a + posX + (posY + 12) * lda;
    // OpenBLAS❗✔️: 	a14 = a + posX + (posY + 13) * lda;
    // OpenBLAS❗✔️: 	a15 = a + posX + (posY + 14) * lda;
    // OpenBLAS❗✔️: 	a16 = a + posX + (posY + 15) * lda;
    // OpenBLAS❗✔️:       } else {
    // OpenBLAS❗✔️: 	a01 = a + posY + (posX +  0) * lda;
    // OpenBLAS❗✔️: 	a02 = a + posY + (posX +  1) * lda;
    // OpenBLAS❗✔️: 	a03 = a + posY + (posX +  2) * lda;
    // OpenBLAS❗✔️: 	a04 = a + posY + (posX +  3) * lda;
    // OpenBLAS❗✔️: 	a05 = a + posY + (posX +  4) * lda;
    // OpenBLAS❗✔️: 	a06 = a + posY + (posX +  5) * lda;
    // OpenBLAS❗✔️: 	a07 = a + posY + (posX +  6) * lda;
    // OpenBLAS❗✔️: 	a08 = a + posY + (posX +  7) * lda;
    // OpenBLAS❗✔️: 	a09 = a + posY + (posX +  8) * lda;
    // OpenBLAS❗✔️: 	a10 = a + posY + (posX +  9) * lda;
    // OpenBLAS❗✔️: 	a11 = a + posY + (posX + 10) * lda;
    // OpenBLAS❗✔️: 	a12 = a + posY + (posX + 11) * lda;
    // OpenBLAS❗✔️: 	a13 = a + posY + (posX + 12) * lda;
    // OpenBLAS❗✔️: 	a14 = a + posY + (posX + 13) * lda;
    // OpenBLAS❗✔️: 	a15 = a + posY + (posX + 14) * lda;
    // OpenBLAS❗✔️: 	a16 = a + posY + (posX + 15) * lda;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       i = (m >> 4);
    // OpenBLAS❗✔️:       if (i > 0) {
    // OpenBLAS❗✔️: 	do {
    // OpenBLAS❗✔️: 	  if (X < posY) {
    // OpenBLAS❗✔️: 	    a01 += 16;
    // OpenBLAS❗✔️: 	    a02 += 16;
    // OpenBLAS❗✔️: 	    a03 += 16;
    // OpenBLAS❗✔️: 	    a04 += 16;
    // OpenBLAS❗✔️: 	    a05 += 16;
    // OpenBLAS❗✔️: 	    a06 += 16;
    // OpenBLAS❗✔️: 	    a07 += 16;
    // OpenBLAS❗✔️: 	    a08 += 16;
    // OpenBLAS❗✔️: 	    a09 += 16;
    // OpenBLAS❗✔️: 	    a10 += 16;
    let (mut i, mut p) = (0, 0);
    while i < m {
        let h = row_tile(m - i);
        for l in 0..k {
            for ii in 0..h {
                out[p] = triangular(a, shared, row + i + ii, col + l, upper, unit);
                p += 1;
            }
        }
        i += h;
    }
}
fn pack_tri_b(
    k: usize,
    n: usize,
    b: Matrix<'_>,
    shared: &[f64],
    row: usize,
    col: usize,
    upper: bool,
    unit: bool,
    out: &mut [f64],
) {
    // OpenBLAS❗✔️: #include "common.h"
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: int CNAME(BLASLONG m, BLASLONG n, FLOAT *a, BLASLONG lda, BLASLONG posX, BLASLONG posY, FLOAT *b){
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   BLASLONG i, js;
    // OpenBLAS❗✔️:   BLASLONG X;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   FLOAT data01, data02, data03, data04;
    // OpenBLAS❗✔️:   FLOAT *ao1, *ao2;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   js = (n >> 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (js > 0){
    // OpenBLAS❗✔️:     do {
    // OpenBLAS❗✔️:       X = posX;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (posX <= posY) {
    // OpenBLAS❗✔️: 	ao1 = a + posX + (posY + 0) * lda;
    // OpenBLAS❗✔️: 	ao2 = a + posX + (posY + 1) * lda;
    // OpenBLAS❗✔️:       } else {
    // OpenBLAS❗✔️: 	ao1 = a + posY + (posX + 0) * lda;
    // OpenBLAS❗✔️: 	ao2 = a + posY + (posX + 1) * lda;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       i = (m >> 1);
    // OpenBLAS❗✔️:       if (i > 0) {
    // OpenBLAS❗✔️: 	do {
    // OpenBLAS❗✔️: 	  if (X < posY) {
    // OpenBLAS❗✔️: 	    data01 = *(ao1 + 0);
    // OpenBLAS❗✔️: 	    data02 = *(ao1 + 1);
    // OpenBLAS❗✔️: 	    data03 = *(ao2 + 0);
    // OpenBLAS❗✔️: 	    data04 = *(ao2 + 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	    b[ 0] = data01;
    // OpenBLAS❗✔️: 	    b[ 1] = data03;
    // OpenBLAS❗✔️: 	    b[ 2] = data02;
    // OpenBLAS❗✔️: 	    b[ 3] = data04;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	    ao1 += 2;
    // OpenBLAS❗✔️: 	    ao2 += 2;
    // OpenBLAS❗✔️: 	    b   += 4;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  } else
    // OpenBLAS❗✔️: 	    if (X > posY) {
    // OpenBLAS❗✔️: 	      ao1 += 2 * lda;
    // OpenBLAS❗✔️: 	      ao2 += 2 * lda;
    // OpenBLAS❗✔️: 	      b += 4;
    // OpenBLAS❗✔️: 	    } else {
    // OpenBLAS❗✔️: #ifdef UNIT
    // OpenBLAS❗✔️: 	      data03 = *(ao2 + 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	      b[ 0] = ONE;
    // OpenBLAS❗✔️: 	      b[ 1] = data03;
    // OpenBLAS❗✔️: 	      b[ 2] = ZERO;
    // OpenBLAS❗✔️: 	      b[ 3] = ONE;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	      data01 = *(ao1 + 0);
    // OpenBLAS❗✔️: 	      data03 = *(ao2 + 0);
    // OpenBLAS❗✔️: 	      data04 = *(ao2 + 1);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	      b[ 0] = data01;
    // OpenBLAS❗✔️: 	      b[ 1] = data03;
    // OpenBLAS❗✔️: 	      b[ 2] = ZERO;
    // OpenBLAS❗✔️: 	      b[ 3] = data04;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	      ao1 += 2 * lda;
    // OpenBLAS❗✔️: 	      ao2 += 2 * lda;
    // OpenBLAS❗✔️: 	      b += 4;
    // OpenBLAS❗✔️: 	    }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  X += 2;
    // OpenBLAS❗✔️: 	  i --;
    // OpenBLAS❗✔️: 	} while (i > 0);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       if (m & 1) {
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (X < posY) {
    // OpenBLAS❗✔️: 	  data01 = *(ao1 + 0);
    // OpenBLAS❗✔️: 	  data03 = *(ao2 + 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  b[ 0] = data01;
    // OpenBLAS❗✔️: 	  b[ 1] = data03;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	  /* ao1 += 1;
    let (mut j, mut p) = (0, 0);
    while j < n {
        let w = col_tile(n - j);
        for l in 0..k {
            for jj in 0..w {
                out[p] = triangular(b, shared, row + l, col + j + jj, upper, unit);
                p += 1;
            }
        }
        j += w;
    }
}
fn trmm_right(
    upper: bool,
    unit: bool,
    m: usize,
    n: usize,
    a: Matrix<'_>,
    data: &mut [f64],
    bo: usize,
    ldb: usize,
) {
    // OpenBLAS❗✔️:     if ((beta[0] != ONE) || (beta[1] != ZERO))
    // OpenBLAS❗✔️:       GEMM_BETA(m, n, 0, beta[0], beta[1], NULL, 0, NULL, 0, b, ldb);
    // OpenBLAS❗✔️:     if ((beta[0] == ZERO) && (beta[1] == ZERO)) return 0;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if (!defined(UPPER) && !defined(TRANSA)) || (defined(UPPER) && defined(TRANSA))
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   for(js = 0; js < n; js += GEMM_R){
    // OpenBLAS❗✔️:     min_j = n - js;
    // OpenBLAS❗✔️:     if (min_j > GEMM_R) min_j = GEMM_R;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = js; ls < js + min_j; ls += GEMM_Q){
    // OpenBLAS❗✔️:       min_l = js + min_j - ls;
    // OpenBLAS❗✔️:       if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:       min_i = m;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_ITCOPY(min_l, min_i, b + (ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = 0; jjs < ls - js; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = ls - js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️: 	else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	GEMM_ONCOPY(min_l, min_jj, a + (ls + (js + jjs) * lda) * COMPSIZE, lda, sb + min_l * jjs * COMPSIZE);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	GEMM_OTCOPY(min_l, min_jj, a + ((js + jjs) + ls * lda) * COMPSIZE, lda, sb + min_l * jjs * COMPSIZE);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb + min_l * jjs * COMPSIZE,
    // OpenBLAS❗✔️: 		    b + ((js + jjs) * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = 0; jjs < min_l; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = min_l - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️: 	else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	TRMM_OLNCOPY(min_l, min_jj, a, lda, ls, ls + jjs, sb + min_l * (ls - js + jjs) * COMPSIZE);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	TRMM_OUTCOPY(min_l, min_jj, a, lda, ls, ls + jjs, sb + min_l * (ls - js + jjs) * COMPSIZE);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_T(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa,
    // OpenBLAS❗✔️: 		      sb + (ls - js + jjs) * min_l * COMPSIZE,
    // OpenBLAS❗✔️: 		      b + ((ls + jjs) * ldb) * COMPSIZE, ldb, -jjs);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = min_i; is < m; is += GEMM_P){
    // OpenBLAS❗✔️: 	min_i = m - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_ITCOPY(min_l, min_i, b + (is + ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, ls - js, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb,
    // OpenBLAS❗✔️: 		    b + (is + js * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_T(min_i, min_l, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa,
    // OpenBLAS❗✔️: 		      sb + (ls - js) * min_l * COMPSIZE,
    // OpenBLAS❗✔️: 		      b + (is + ls * ldb) * COMPSIZE, ldb, 0);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = js + min_j; ls < n; ls += GEMM_Q){
    // OpenBLAS❗✔️:       min_l = n - ls;
    // OpenBLAS❗✔️:       if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:       min_i = m;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_ITCOPY(min_l, min_i, b + (ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️: 	else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	GEMM_ONCOPY(min_l, min_jj, a + (ls + jjs * lda) * COMPSIZE, lda, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	GEMM_OTCOPY(min_l, min_jj, a + (jjs + ls * lda) * COMPSIZE, lda, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb + min_l * (jjs - js) * COMPSIZE,
    // OpenBLAS❗✔️: 		    b + (jjs * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = min_i; is < m; is += GEMM_P){
    // OpenBLAS❗✔️: 	min_i = m - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_ITCOPY(min_l, min_i, b + (is + ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb, b + (is + js * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:   for(js = n; js > 0; js -= GEMM_R){
    // OpenBLAS❗✔️:     min_j = js;
    // OpenBLAS❗✔️:     if (min_j > GEMM_R) min_j = GEMM_R;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     start_ls = js - min_j;
    // OpenBLAS❗✔️:     while (start_ls + GEMM_Q < js) start_ls += GEMM_Q;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = start_ls; ls >= js - min_j; ls -= GEMM_Q){
    // OpenBLAS❗✔️:       min_l = js - ls;
    // OpenBLAS❗✔️:       if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:       min_i = m;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_ITCOPY(min_l, min_i, b + (ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = 0; jjs < min_l; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = min_l - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️: 	else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	TRMM_OUNCOPY(min_l, min_jj, a, lda, ls, ls + jjs, sb + min_l * jjs * COMPSIZE);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	TRMM_OLTCOPY(min_l, min_jj, a, lda, ls, ls + jjs, sb + min_l * jjs * COMPSIZE);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_N(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa,
    // OpenBLAS❗✔️: 		      sb + min_l * jjs * COMPSIZE,
    // OpenBLAS❗✔️: 		      b + ((ls + jjs) * ldb) * COMPSIZE, ldb, -jjs);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = 0; jjs < js - ls - min_l; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = js - ls - min_l - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️: 	else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	GEMM_ONCOPY(min_l, min_jj, a + (ls + (ls + min_l + jjs) * lda) * COMPSIZE, lda,
    // OpenBLAS❗✔️: 		    sb + min_l * (min_l + jjs) * COMPSIZE);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	GEMM_OTCOPY(min_l, min_jj, a + ((ls + min_l + jjs) + ls * lda) * COMPSIZE, lda,
    // OpenBLAS❗✔️: 		    sb + min_l * (min_l + jjs) * COMPSIZE);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa,
    // OpenBLAS❗✔️: 		    sb + min_l * (min_l + jjs) * COMPSIZE,
    // OpenBLAS❗✔️: 		    b + ((ls + min_l + jjs) * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = min_i; is < m; is += GEMM_P){
    // OpenBLAS❗✔️: 	min_i = m - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_ITCOPY(min_l, min_i, b + (is + ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_N(min_i, min_l, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa,
    // OpenBLAS❗✔️: 		      sb,
    // OpenBLAS❗✔️: 		      b + (is + ls * ldb) * COMPSIZE, ldb, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	if (js - ls - min_l > 0) {
    // OpenBLAS❗✔️: 	  GEMM_KERNEL(min_i, js - ls - min_l, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa,
    // OpenBLAS❗✔️: 		      sb + min_l * min_l * COMPSIZE,
    // OpenBLAS❗✔️: 		      b + (is + (ls + min_l) * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = 0; ls < js - min_j; ls += GEMM_Q){
    // OpenBLAS❗✔️:       min_l = js - min_j - ls;
    // OpenBLAS❗✔️:       if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:       min_i = m;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_ITCOPY(min_l, min_i, b + (ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️: 	else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	GEMM_ONCOPY(min_l, min_jj, a + (ls + (jjs - min_j) * lda) * COMPSIZE, lda, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	GEMM_OTCOPY(min_l, min_jj, a + ((jjs - min_j) + ls * lda) * COMPSIZE, lda, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb + min_l * (jjs - js) * COMPSIZE,
    // OpenBLAS❗✔️: 		    b + ((jjs - min_j) * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = min_i; is < m; is += GEMM_P){
    // OpenBLAS❗✔️: 	min_i = m - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_ITCOPY(min_l, min_i, b + (is + ls * ldb) * COMPSIZE, ldb, sa);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb, b + (is + (js - min_j) * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   return 0;
    // OpenBLAS❗✔️: }
    let bm = Matrix {
        separate: None,
        offset: bo,
        ld: ldb,
        trans: Transpose::NoTrans,
    };
    let mut sa = vec![0.; P * Q];
    let mut sb = vec![0.; Q * n.min(R)];
    let mut edge = if upper { n } else { 0 };
    while if upper { edge > 0 } else { edge < n } {
        let nj = if upper {
            edge.min(R)
        } else {
            (n - edge).min(R)
        };
        let js = if upper { edge - nj } else { edge };
        let je = js + nj;
        let mut cursor = if upper { js + (nj - 1) / Q * Q } else { js };
        loop {
            let ls = cursor;
            let kl = (je - ls).min(Q);
            let first = m.min(P);
            pack_a(first, kl, bm, data, 0, ls, &mut sa[..first * kl]);
            let (offstart, offend) = if upper { (ls + kl, je) } else { (js, ls) };
            // With a lower multiplier, earlier columns are updated before
            // overwriting this diagonal block; with upper, source reverses it.
            if !upper {
                for (j, w) in driver_chunks(offstart, offend) {
                    let bp = (j - js) * kl;
                    pack_b(kl, w, a, data, ls, j, &mut sb[bp..bp + kl * w]);
                    packed_kernel(
                        first,
                        w,
                        kl,
                        1.,
                        &sa[..first * kl],
                        &sb[bp..bp + kl * w],
                        data,
                        bo + j * ldb,
                        ldb,
                    );
                }
            }
            for (j, w) in driver_chunks(ls, ls + kl) {
                let bp = (j - js) * kl;
                pack_tri_b(kl, w, a, data, ls, j, upper, unit, &mut sb[bp..bp + kl * w]);
                packed_product(
                    first,
                    w,
                    kl,
                    1.,
                    &sa[..first * kl],
                    &sb[bp..bp + kl * w],
                    data,
                    bo + j * ldb,
                    ldb,
                    Some(TriKernel {
                        side: Side::Right,
                        upper,
                        diagonal: (j - ls) as isize,
                    }),
                );
            }
            if upper {
                for (j, w) in driver_chunks(offstart, offend) {
                    let bp = (j - js) * kl;
                    pack_b(kl, w, a, data, ls, j, &mut sb[bp..bp + kl * w]);
                    packed_kernel(
                        first,
                        w,
                        kl,
                        1.,
                        &sa[..first * kl],
                        &sb[bp..bp + kl * w],
                        data,
                        bo + j * ldb,
                        ldb,
                    );
                }
            }
            for i in (first..m).step_by(P) {
                let h = (m - i).min(P);
                pack_a(h, kl, bm, data, i, ls, &mut sa[..h * kl]);
                if !upper && offstart < offend {
                    packed_kernel(
                        h,
                        offend - offstart,
                        kl,
                        1.,
                        &sa[..h * kl],
                        &sb[..(offend - offstart) * kl],
                        data,
                        bo + i + js * ldb,
                        ldb,
                    );
                }
                let bp = (ls - js) * kl;
                packed_product(
                    h,
                    kl,
                    kl,
                    1.,
                    &sa[..h * kl],
                    &sb[bp..bp + kl * kl],
                    data,
                    bo + i + ls * ldb,
                    ldb,
                    Some(TriKernel {
                        side: Side::Right,
                        upper,
                        diagonal: 0,
                    }),
                );
                if upper && offstart < offend {
                    let bp = (offstart - js) * kl;
                    packed_kernel(
                        h,
                        offend - offstart,
                        kl,
                        1.,
                        &sa[..h * kl],
                        &sb[bp..bp + (offend - offstart) * kl],
                        data,
                        bo + i + offstart * ldb,
                        ldb,
                    );
                }
            }
            if upper {
                if cursor == js {
                    break;
                }
                cursor -= Q;
            } else {
                cursor += kl;
                if cursor >= je {
                    break;
                }
            }
        }
        let (external_start, external_end) = if upper { (0, js) } else { (je, n) };
        for ls in (external_start..external_end).step_by(Q) {
            let kl = (external_end - ls).min(Q);
            let first = m.min(P);
            pack_a(first, kl, bm, data, 0, ls, &mut sa[..first * kl]);
            for (j, w) in driver_chunks(js, je) {
                let bp = (j - js) * kl;
                pack_b(kl, w, a, data, ls, j, &mut sb[bp..bp + kl * w]);
                packed_kernel(
                    first,
                    w,
                    kl,
                    1.,
                    &sa[..first * kl],
                    &sb[bp..bp + kl * w],
                    data,
                    bo + j * ldb,
                    ldb,
                );
            }
            for i in (first..m).step_by(P) {
                let h = (m - i).min(P);
                pack_a(h, kl, bm, data, i, ls, &mut sa[..h * kl]);
                packed_kernel(
                    h,
                    nj,
                    kl,
                    1.,
                    &sa[..h * kl],
                    &sb[..nj * kl],
                    data,
                    bo + i + js * ldb,
                    ldb,
                );
            }
        }
        edge = if upper { js } else { je };
    }
}
fn left_rows(m: usize) -> usize {
    let h = m.min(P);
    if h > 4 { h / 4 * 4 } else { h }
}
fn trmm_left(
    upper: bool,
    unit: bool,
    m: usize,
    n: usize,
    a: Matrix<'_>,
    data: &mut [f64],
    bo: usize,
    ldb: usize,
) {
    // OpenBLAS❗✔️:     if ((beta[0] != ONE) || (beta[1] != ZERO))
    // OpenBLAS❗✔️:       GEMM_BETA(m, n, 0, beta[0], beta[1], NULL, 0, NULL, 0, b, ldb);
    // OpenBLAS❗✔️:     if ((beta[0] == ZERO) && (beta[1] == ZERO)) return 0;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   for(js = 0; js < n; js += GEMM_R){
    // OpenBLAS❗✔️:     min_j = n - js;
    // OpenBLAS❗✔️:     if (min_j > GEMM_R) min_j = GEMM_R;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if (defined(UPPER) && !defined(TRANSA)) || (!defined(UPPER) && defined(TRANSA))
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     min_l = m;
    // OpenBLAS❗✔️:     if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:     min_i = min_l;
    // OpenBLAS❗✔️:     if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:     if( min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️:         min_i =  (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️:     TRMM_IUTCOPY(min_l, min_i, a, lda, 0, 0, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     TRMM_ILNCOPY(min_l, min_i, a, lda, 0, 0, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️:       min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️:       /* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️:       if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️:       else
    // OpenBLAS❗✔️:       	if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_ONCOPY(min_l, min_jj, b + (jjs * ldb) * COMPSIZE, ldb, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(outercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       TRMM_KERNEL_N(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb + min_l * (jjs - js) * COMPSIZE, b + (jjs * ldb) * COMPSIZE, ldb, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(is = min_i; is < min_l; is += min_i){
    // OpenBLAS❗✔️:       min_i = min_l - is;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:       if( min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️:           min_i =  (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:         }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️:       TRMM_IUTCOPY(min_l, min_i, a, lda, 0, is, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       TRMM_ILNCOPY(min_l, min_i, a, lda, 0, is, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       TRMM_KERNEL_N(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb, b + (is + js * ldb) * COMPSIZE, ldb, is);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = min_l; ls < m; ls += GEMM_Q){
    // OpenBLAS❗✔️:       min_l = m - ls;
    // OpenBLAS❗✔️:       if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:       min_i = ls;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:       if( min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️:           min_i =  (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:           }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️:       GEMM_ITCOPY(min_l, min_i, a + (ls * lda) * COMPSIZE, lda, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       GEMM_INCOPY(min_l, min_i, a + (ls      ) * COMPSIZE, lda, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:         if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️:         else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_ONCOPY(min_l, min_jj, b + (ls + jjs * ldb) * COMPSIZE, ldb, sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(gemmcost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb + min_l * (jjs - js) * COMPSIZE,
    // OpenBLAS❗✔️: 		    b + (jjs * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(gemmcost);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = min_i; is < ls; is += min_i){
    // OpenBLAS❗✔️: 	min_i = ls - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️: 	if( min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️: 	    min_i =  (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:           }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	GEMM_ITCOPY(min_l, min_i, a + (is + ls * lda) * COMPSIZE, lda, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	GEMM_INCOPY(min_l, min_i, a + (ls + is * lda) * COMPSIZE, lda, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb, b + (is + js * ldb) * COMPSIZE, ldb);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(gemmcost);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = ls; is < ls + min_l; is += min_i){
    // OpenBLAS❗✔️: 	min_i = ls + min_l - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️: 	if( min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️: 	    min_i =  (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	TRMM_IUTCOPY(min_l, min_i, a, lda, ls, is, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	TRMM_ILNCOPY(min_l, min_i, a, lda, ls, is, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_N(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa, sb, b + (is + js * ldb) * COMPSIZE, ldb, is - ls);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     min_l = m;
    // OpenBLAS❗✔️:     if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:     min_i = min_l;
    // OpenBLAS❗✔️:     if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:     if (min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️:         min_i = (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️:     TRMM_ILTCOPY(min_l, min_i, a, lda, m - min_l, m - min_l, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     TRMM_IUNCOPY(min_l, min_i, a, lda, m - min_l, m - min_l, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️:       min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️:       /* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️:       if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️:       else
    // OpenBLAS❗✔️:         if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       GEMM_ONCOPY(min_l, min_jj, b + (m - min_l + jjs * ldb) * COMPSIZE, ldb,
    // OpenBLAS❗✔️: 		  sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(outercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       TRMM_KERNEL_T(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb + min_l * (jjs - js) * COMPSIZE,
    // OpenBLAS❗✔️: 		    b + (m - min_l + jjs * ldb) * COMPSIZE, ldb, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(is = m - min_l + min_i; is < m; is += min_i){
    // OpenBLAS❗✔️:       min_i = m - is;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:       if (min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️:           min_i = (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️:       TRMM_ILTCOPY(min_l, min_i, a, lda, m - min_l, is, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       TRMM_IUNCOPY(min_l, min_i, a, lda, m - min_l, is, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       TRMM_KERNEL_T(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		    ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		    sa, sb, b + (is + js * ldb) * COMPSIZE, ldb, is - m + min_l);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:     }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     for(ls = m - min_l; ls > 0; ls -= GEMM_Q){
    // OpenBLAS❗✔️:       min_l = ls;
    // OpenBLAS❗✔️:       if (min_l > GEMM_Q) min_l = GEMM_Q;
    // OpenBLAS❗✔️:       min_i = min_l;
    // OpenBLAS❗✔️:       if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️:       if (min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️:           min_i = (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️:       TRMM_ILTCOPY(min_l, min_i, a, lda, ls - min_l, ls - min_l, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:       TRMM_IUNCOPY(min_l, min_i, a, lda, ls - min_l, ls - min_l, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(jjs = js; jjs < js + min_j; jjs += min_jj){
    // OpenBLAS❗✔️: 	min_jj = min_j + js - jjs;
    // OpenBLAS❗✔️: #if defined(SKYLAKEX) || defined(COOPERLAKE) || defined(SAPPHIRERAPIDS)
    // OpenBLAS❗✔️: 	/* the current AVX512 s/d/c/z GEMM kernel requires n>=6*GEMM_UNROLL_N to achieve the best performance */
    // OpenBLAS❗✔️: 	if (min_jj >= 6*GEMM_UNROLL_N) min_jj = 6*GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:         if (min_jj >= GEMM_UNROLL_N*3) min_jj = GEMM_UNROLL_N*3;
    // OpenBLAS❗✔️:         else
    // OpenBLAS❗✔️: 	  if (min_jj > GEMM_UNROLL_N) min_jj = GEMM_UNROLL_N;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_ONCOPY(min_l, min_jj, b + (ls - min_l + jjs * ldb) * COMPSIZE, ldb,
    // OpenBLAS❗✔️: 		    sb + min_l * (jjs - js) * COMPSIZE);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(outercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_T(min_i, min_jj, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa, sb + min_l * (jjs - js) * COMPSIZE,
    // OpenBLAS❗✔️: 		      b + (ls - min_l + jjs * ldb) * COMPSIZE, ldb, 0);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = ls - min_l + min_i; is < ls; is += min_i){
    // OpenBLAS❗✔️: 	min_i = ls - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️: 	    min_i = (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	TRMM_ILTCOPY(min_l, min_i, a, lda, ls - min_l, is, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	TRMM_IUNCOPY(min_l, min_i, a, lda, ls - min_l, is, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	TRMM_KERNEL_T(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    // OpenBLAS❗✔️: 		      ZERO,
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️: 		      sa, sb, b + (is + js * ldb) * COMPSIZE, ldb, is - ls + min_l);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(trmmcost);
    // OpenBLAS❗✔️:       }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:       for(is = ls; is < m; is += min_i){
    // OpenBLAS❗✔️: 	min_i = m - is;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_P) min_i = GEMM_P;
    // OpenBLAS❗✔️: 	if (min_i > GEMM_UNROLL_M){
    // OpenBLAS❗✔️: 	    min_i = (min_i / GEMM_UNROLL_M) * GEMM_UNROLL_M;
    // OpenBLAS❗✔️: 	}
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #ifndef TRANSA
    // OpenBLAS❗✔️: 	GEMM_ITCOPY(min_l, min_i, a + (is + (ls - min_l) * lda) * COMPSIZE, lda, sa);
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️: 	GEMM_INCOPY(min_l, min_i, a + ((ls - min_l) + is * lda) * COMPSIZE, lda, sa);
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	STOP_RPCC(innercost);
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	START_RPCC();
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: 	GEMM_KERNEL(min_i, min_j, min_l, dp1,
    // OpenBLAS❗✔️: #ifdef COMPLEX
    let bm = Matrix {
        separate: None,
        offset: bo,
        ld: ldb,
        trans: Transpose::NoTrans,
    };
    let mut sa = vec![0.; P * Q];
    let mut sb = vec![0.; Q * n.min(R)];
    for js in (0..n).step_by(R) {
        let nj = (n - js).min(R);
        let mut edge = if upper { 0 } else { m };
        while if upper { edge < m } else { edge > 0 } {
            let kl = if upper {
                (m - edge).min(Q)
            } else {
                edge.min(Q)
            };
            let ls = if upper { edge } else { edge - kl };
            let le = ls + kl;
            let (offstart, offend) = if upper { (0, ls) } else { (le, m) };
            // Source upper path packs the whole B panel while updating the
            // first off-diagonal A panel; lower packs it with the first
            // triangular A panel. The data are retained for remaining rows.
            if upper && offend > 0 {
                let first = left_rows(offend);
                pack_a(first, kl, a, data, 0, ls, &mut sa[..first * kl]);
                for (j, w) in driver_chunks(js, js + nj) {
                    let bp = (j - js) * kl;
                    pack_b(kl, w, bm, data, ls, j, &mut sb[bp..bp + kl * w]);
                    packed_kernel(
                        first,
                        w,
                        kl,
                        1.,
                        &sa[..first * kl],
                        &sb[bp..bp + kl * w],
                        data,
                        bo + j * ldb,
                        ldb,
                    );
                }
                let mut i = first;
                while i < offend {
                    let h = left_rows(offend - i);
                    pack_a(h, kl, a, data, i, ls, &mut sa[..h * kl]);
                    packed_kernel(
                        h,
                        nj,
                        kl,
                        1.,
                        &sa[..h * kl],
                        &sb[..nj * kl],
                        data,
                        bo + i + js * ldb,
                        ldb,
                    );
                    i += h;
                }
            }
            let first = left_rows(kl);
            pack_tri_a(
                first,
                kl,
                a,
                data,
                ls,
                ls,
                upper,
                unit,
                &mut sa[..first * kl],
            );
            if !upper || ls == 0 {
                for (j, w) in driver_chunks(js, js + nj) {
                    let bp = (j - js) * kl;
                    pack_b(kl, w, bm, data, ls, j, &mut sb[bp..bp + kl * w]);
                    packed_product(
                        first,
                        w,
                        kl,
                        1.,
                        &sa[..first * kl],
                        &sb[bp..bp + kl * w],
                        data,
                        bo + ls + j * ldb,
                        ldb,
                        Some(TriKernel {
                            side: Side::Left,
                            upper,
                            diagonal: 0,
                        }),
                    );
                }
            } else {
                packed_product(
                    first,
                    nj,
                    kl,
                    1.,
                    &sa[..first * kl],
                    &sb[..nj * kl],
                    data,
                    bo + ls + js * ldb,
                    ldb,
                    Some(TriKernel {
                        side: Side::Left,
                        upper,
                        diagonal: 0,
                    }),
                );
            }
            let mut i = ls + first;
            while i < le {
                let h = left_rows(le - i);
                pack_tri_a(h, kl, a, data, i, ls, upper, unit, &mut sa[..h * kl]);
                packed_product(
                    h,
                    nj,
                    kl,
                    1.,
                    &sa[..h * kl],
                    &sb[..nj * kl],
                    data,
                    bo + i + js * ldb,
                    ldb,
                    Some(TriKernel {
                        side: Side::Left,
                        upper,
                        diagonal: (i - ls) as isize,
                    }),
                );
                i += h;
            }
            if !upper {
                let mut i = offstart;
                while i < offend {
                    let h = left_rows(offend - i);
                    pack_a(h, kl, a, data, i, ls, &mut sa[..h * kl]);
                    packed_kernel(
                        h,
                        nj,
                        kl,
                        1.,
                        &sa[..h * kl],
                        &sb[..nj * kl],
                        data,
                        bo + i + js * ldb,
                        ldb,
                    );
                    i += h;
                }
            }
            edge = if upper { le } else { ls };
        }
    }
}
fn trmm_inner(
    side: Side,
    triangle: Triangle,
    trans: Transpose,
    diag: Diagonal,
    m: usize,
    n: usize,
    alpha: f64,
    a: Matrix<'_>,
    b: &mut [f64],
    bo: usize,
    ldb: usize,
) -> Result<(), Blas3Error> {
    // OpenBLAS❗✔️:     m = m_to - m_from;
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:     b += m_from * COMPSIZE;
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   if (beta) {
    // OpenBLAS❗✔️: #ifndef COMPLEX
    // OpenBLAS❗✔️:     if (beta[0] != ONE)
    // OpenBLAS❗✔️:       GEMM_BETA(m, n, 0, beta[0], NULL, 0, NULL, 0, b, ldb);
    // OpenBLAS❗✔️:     if (beta[0] == ZERO) return 0;
    // OpenBLAS❗✔️: #else
    // OpenBLAS❗✔️:     if ((beta[0] != ONE) || (beta[1] != ZERO))
    // OpenBLAS❗✔️:       GEMM_BETA(m, n, 0, beta[0], beta[1], NULL, 0, NULL, 0, b, ldb);
    // OpenBLAS❗✔️:     if ((beta[0] == ZERO) && (beta[1] == ZERO)) return 0;
    // OpenBLAS❗✔️: #endif
    // OpenBLAS❗✔️:   }
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️: #if (!defined(UPPER) && !defined(TRANSA)) || (defined(UPPER) && defined(TRANSA))
    // OpenBLAS❗✔️:
    // OpenBLAS❗✔️:   for(js = 0; js < n; js += GEMM_R){
    // OpenBLAS❗✔️:     min_j = n - js;
    let dim = if side == Side::Left { m } else { n };
    op_storage("DTRMM", "A", dim, dim, a, b.len(), 9)?;
    storage("DTRMM", "B", m, n, ldb, bo, b.len(), 11)?;
    independent(dim, dim, a, m, n, bo, ldb, "DTRMM", 8)?;
    if m == 0 || n == 0 {
        return Ok(());
    }
    scale(m, n, alpha, b, bo, ldb);
    if alpha == 0. {
        return Ok(());
    }
    let upper = (triangle == Triangle::Upper) != (trans == Transpose::Trans);
    if side == Side::Right {
        trmm_right(upper, diag == Diagonal::Unit, m, n, a, b, bo, ldb);
    } else {
        trmm_left(upper, diag == Diagonal::Unit, m, n, a, b, bo, ldb);
    }
    Ok(())
}
#[allow(clippy::too_many_arguments)]
pub(super) fn trmm(
    side: Side,
    triangle: Triangle,
    trans: Transpose,
    diag: Diagonal,
    m: usize,
    n: usize,
    alpha: f64,
    a: &[f64],
    lda: usize,
    b: &mut [f64],
    ldb: usize,
) -> Result<(), Blas3Error> {
    trmm_inner(
        side,
        triangle,
        trans,
        diag,
        m,
        n,
        alpha,
        Matrix {
            separate: Some(a),
            offset: 0,
            ld: lda,
            trans,
        },
        b,
        0,
        ldb,
    )
}
#[cfg(test)]
mod tests {
    use super::*;
    fn data(n: usize, seed: usize) -> Vec<f64> {
        (0..n)
            .map(|i| (((i * 37 + seed * 13) % 127) as f64 - 63.) / 17.)
            .collect()
    }
    fn hash(v: &[f64]) -> u64 {
        v.iter().fold(0xcbf29ce484222325_u64, |h, x| {
            (h ^ x.to_bits()).wrapping_mul(0x100000001b3)
        })
    }
    #[test]
    fn openblas3_packing_block_tails_and_transposes() {
        // Actual OpenBLAS 446c single-thread Haswell output bits, including
        // untouched column padding. One owner regression exercises dispatch,
        // packing, Haswell P512/Q256/R15856 boundaries, transpose and
        // triangular kernels. Reuse the existing case inventory at the new limits.
        use Transpose::{NoTrans as N, Trans as T};
        let mut failures = Vec::new();
        let gemm_cases: &[(Transpose, Transpose, usize, usize, usize, u64)] = &[
            (N, N, 3, 7, 35, 1573173330359592581),
            (N, N, 7, 5, 13, 14514763803031683431),
            (T, N, 7, 5, 35, 9438586125807380445),
            (N, T, 7, 5, 13, 6424487166003320917),
            (T, T, 7, 5, 13, 1675347107558246915),
            (N, N, 23, 59, 769, 6211065254276530140),
            (N, T, 23, 59, 769, 9845401307475001287),
            (T, N, 23, 59, 769, 1038728067119210176),
            (T, T, 23, 59, 769, 14356698557702036402),
            (N, N, 1025, 5, 769, 14356065648537650992),
            (N, N, 2, 15857, 65, 3563321669991225841),
        ];
        for &(ta, tb, m, n, k, expected) in gemm_cases {
            let lda = if ta == N { m + 1 } else { k + 1 };
            let ldb = if tb == N { k + 1 } else { n + 1 };
            let ldc = m + 2;
            let a = data(lda * if ta == N { k } else { m }, 1);
            let b = data(ldb * if tb == N { n } else { k }, 2);
            let mut c = data(ldc * n, 3);
            gemm(ta, tb, m, n, k, 0.7, &a, lda, &b, ldb, -0.3, &mut c, ldc).unwrap();
            let actual = hash(&c);
            if actual != expected {
                failures.push(format!(
                    "GEMM {ta:?}/{tb:?} {m}/{n}/{k}: {actual} != {expected}"
                ));
            }
        }
        // x86_64 does not enable GEMM_GEMV_FORWARD. These axes still use
        // packed GEMM, including the Haswell K=15/K=16 tail boundary.
        let b0_cases: &[(Transpose, Transpose, usize, usize, usize, u64)] = &[
            (N, N, 1, 10, 10, 14230941537548679026),
            (N, T, 1, 10, 10, 16072053539473217814),
            (T, N, 1, 10, 10, 13854560869759696902),
            (T, T, 1, 10, 10, 15998136326706971664),
            (N, N, 11, 1, 35, 14711377942396529793),
            (N, T, 11, 1, 35, 16652729581800773255),
            (T, N, 11, 1, 35, 13143651977224604567),
            (T, T, 11, 1, 35, 13928519962936752755),
            (N, N, 11, 10, 15, 11042005802762824451),
            (N, N, 11, 10, 16, 15922340371481246961),
        ];
        for &(ta, tb, m, n, k, expected) in b0_cases {
            let lda = if ta == N { m + 1 } else { k + 1 };
            let ldb = if tb == N { k + 1 } else { n + 1 };
            let ldc = m + 2;
            let a = data(lda * if ta == N { k } else { m }, 1);
            let b = data(ldb * if tb == N { n } else { k }, 2);
            let mut c = data(ldc * n, 3);
            gemm(ta, tb, m, n, k, 1., &a, lda, &b, ldb, 0., &mut c, ldc).unwrap();
            let actual = hash(&c);
            if actual != expected {
                failures.push(format!(
                    "B0 GEMM {ta:?}/{tb:?} {m}/{n}/{k}: {actual} != {expected}"
                ));
            }
        }
        let syr_cases: &[(usize, usize, u64)] = &[
            (35, 13, 15563125176804492546),
            (199, 385, 12105799928575443333),
        ];
        for &(n, k, expected) in syr_cases {
            let a = data((n + 1) * k, 1);
            let b = data((n + 2) * k, 2);
            let mut c = data((n + 3) * n, 3);
            syr2k_lower(n, k, 0.7, &a, n + 1, &b, n + 2, -0.3, &mut c, n + 3).unwrap();
            let actual = hash(&c);
            if actual != expected {
                failures.push(format!("SYR2K {n}/{k}: {actual} != {expected}"));
            }
        }
        use Diagonal::{NonUnit as Full, Unit as One};
        use Side::{Left as L, Right as R};
        use Triangle::{Lower as D, Upper as U};
        let tri_cases: &[(Side, Triangle, Transpose, Diagonal, usize, usize, u64)] = &[
            (L, U, N, One, 23, 13, 12571982123328493091),
            (L, U, N, Full, 23, 13, 4531264665018704557),
            (L, U, T, One, 23, 13, 2645335248108696513),
            (L, U, T, Full, 23, 13, 5221757066948320237),
            (L, D, N, One, 23, 13, 3292963167536706354),
            (L, D, N, Full, 23, 13, 10960104447117391007),
            (L, D, T, One, 23, 13, 12097406972328772067),
            (L, D, T, Full, 23, 13, 411586784957041571),
            (R, U, N, One, 23, 13, 13813673888927659507),
            (R, U, N, Full, 23, 13, 5306101022104563608),
            (R, U, T, One, 23, 13, 3404024769047187135),
            (R, U, T, Full, 23, 13, 11971340069672895643),
            (R, D, N, One, 23, 13, 1645452907573696391),
            (R, D, N, Full, 23, 13, 920749151414252089),
            (R, D, T, One, 23, 13, 18103389760954498740),
            (R, D, T, Full, 23, 13, 12857762030042269809),
            (L, U, N, One, 1025, 13, 4447522550012334403),
            (L, D, N, One, 1025, 13, 1141218351138607099),
            (R, U, N, One, 23, 1025, 13870941053482103635),
            (R, D, N, One, 23, 1025, 438335004963764779),
        ];
        for &(side, tri, trans, diag, m, n, expected) in tri_cases {
            let dim = if side == L { m } else { n };
            let a = data((dim + 1) * dim, 1);
            let mut b = data((m + 2) * n, 2);
            trmm(
                side,
                tri,
                trans,
                diag,
                m,
                n,
                0.7,
                &a,
                dim + 1,
                &mut b,
                m + 2,
            )
            .unwrap();
            let actual = hash(&b);
            if actual != expected {
                failures.push(format!(
                    "TRMM {side:?}/{tri:?}/{trans:?}/{diag:?} {m}/{n}: {actual} != {expected}"
                ));
            }
        }
        {
            let a = data(6, 1);
            let mut shared = data(16, 2);
            let before = shared.clone();
            let mut expected = shared[..2]
                .iter()
                .copied()
                .chain(shared[8..10].iter().copied())
                .collect::<Vec<_>>();
            gemm(
                N,
                N,
                2,
                2,
                3,
                0.7,
                &a,
                2,
                &before[3..],
                8,
                -0.3,
                &mut expected,
                2,
            )
            .unwrap();
            gemm_into_within(
                N,
                N,
                2,
                2,
                3,
                0.7,
                &mut shared,
                MatrixSource::Separate(&a),
                2,
                MatrixSource::Within(3),
                8,
                -0.3,
                0,
                8,
            )
            .unwrap();
            assert_eq!(&shared[..2], &expected[..2]);
            assert_eq!(&shared[8..10], &expected[2..]);
            assert_eq!(&shared[3..6], &before[3..6]);
            assert_eq!(&shared[11..14], &before[11..14]);
            gemm_within(
                N,
                N,
                0,
                2,
                3,
                0.,
                &mut [],
                usize::MAX,
                1,
                usize::MAX,
                3,
                1.,
                usize::MAX,
                1,
            )
            .unwrap();
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }
}
