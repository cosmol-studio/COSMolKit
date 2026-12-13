use crate::CxParseError;
use cosmolkit_model::PropertyText;

pub(crate) fn read_number(text: &[u8], cursor: &mut usize) -> Result<usize, CxParseError> {
    // RDKit✔️🔝: template <typename Iterator>
    // RDKit✔️🔝: bool read_int(Iterator &first, Iterator last, unsigned int &res) {
    // RDKit✔️🔝:   std::string num = "";
    // RDKit✔️🔝:   while (first <= last && *first >= '0' && *first <= '9') {
    // RDKit✔️🔝:     num += *first;
    // RDKit✔️🔝:     ++first;
    // RDKit✔️🔝:   }
    // RDKit✔️🔝:   if (num.empty()) {
    // RDKit✔️🔝:     return false;
    // RDKit✔️🔝:   }
    // RDKit❗✔️:   res = std::atoi(num.c_str());
    // RDKit✔️🔝:   return true;
    // RDKit✔️🔝: }
    // CXSmilesOps.cpp (2026.09.3) converts via signed int, then stores
    // unsigned int. For a decimal outside int, atoi has no portable result.
    // CK checks the u32 destination and never wraps a large index onto a
    // different atom. Consume the entire run even when conversion fails.
    // Borrowing the digits avoids allocating the source's temporary string.
    let start = *cursor;
    while text.get(*cursor).is_some_and(u8::is_ascii_digit) {
        *cursor += 1;
    }
    // Match num.empty() before conversion. Source byte iterators can point
    // to any byte, with no text-validity requirement.
    // No digits leave the iterator/output untouched; conversion failures occur
    // only after the complete digit run has advanced the iterator.
    if *cursor == start {
        return Err(CxParseError::new(start, "invalid CX integer"));
    }
    parse_decimal_u32(&text[start..*cursor])
        .map(|value| value as usize)
        .map_err(|_| CxParseError::new(start, "invalid CX integer"))
}

pub(crate) fn read_pair(
    text: &[u8],
    cursor: &mut usize,
    separator: u8,
) -> Result<(usize, usize), CxParseError> {
    // RDKit✔️✔️: template <typename Iterator>
    // RDKit✔️✔️: bool read_int_pair(Iterator &first, Iterator last, unsigned int &n1,
    // RDKit✔️✔️:                    unsigned int &n2, char sep = '.') {
    // RDKit✔️✔️:   if (!read_int(first, last, n1)) {
    // RDKit✔️✔️:     return false;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   if (first >= last || *first != sep) {
    // RDKit✔️✔️:     return false;
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   ++first;
    // RDKit✔️✔️:   return read_int(first, last, n2);
    // RDKit✔️✔️: }
    let first = read_number(text, cursor)?;
    expect_byte(text, cursor, separator)?;
    let second = read_number(text, cursor)?;
    Ok((first, second))
}

pub(crate) fn parse_delimited_number_list(
    text: &[u8],
    cursor: &mut usize,
    separator: u8,
) -> Result<Vec<usize>, CxParseError> {
    // RDKit✔️🔝: template <typename Iterator>
    // RDKit✔️🔝: bool read_int_list(Iterator &first, Iterator last,
    // RDKit✔️🔝:                    std::vector<unsigned int> &res, char sep = ',') {
    // RDKit✔️🔝:   while (1) {
    // RDKit✔️🔝:     std::string num = "";
    // RDKit✔️🔝:     while (first <= last && *first >= '0' && *first <= '9') {
    // RDKit✔️🔝:       num += *first;
    // RDKit✔️🔝:       ++first;
    // RDKit✔️🔝:     }
    // RDKit✔️🔝:     if (!num.empty()) {
    // RDKit❗✔️:       res.push_back(std::atoi(num.c_str()));
    // RDKit✔️🔝:     }
    // RDKit✔️🔝:     if (first >= last || *first != sep) {
    // RDKit✔️🔝:       break;
    // RDKit✔️🔝:     }
    // RDKit✔️🔝:     ++first;
    // RDKit✔️🔝:   }
    // RDKit✔️🔝:   return true;
    // RDKit✔️🔝: }
    // Each number reuses `read_number`, so the Rust path avoids one temporary
    // owned string per list element while retaining linear scan and order.
    let mut values = Vec::new();
    loop {
        if text.get(*cursor).is_some_and(u8::is_ascii_digit) {
            values.push(read_number(text, cursor)?);
        }
        if text.get(*cursor) != Some(&separator) {
            break;
        }
        *cursor += 1;
    }
    Ok(values)
}

pub(crate) fn read_text_to(
    text: &[u8],
    cursor: &mut usize,
    delimiters: &[u8],
) -> Result<PropertyText, CxParseError> {
    // RDKit✔️✔️: template <typename Iterator>
    // RDKit✔️✔️: std::string read_text_to(Iterator &first, Iterator last, std::string delims) {
    // RDKit✔️✔️:   std::string res = "";
    // RDKit✔️✔️:   Iterator start = first;
    // RDKit✔️✔️:   // EFF: there are certainly faster ways to do this
    // RDKit✔️✔️:   while (first <= last && delims.find_first_of(*first) == std::string::npos) {
    // RDKit✔️✔️:     if (*first == '&' && std::distance(first, last) > 2 &&
    // RDKit✔️✔️:         *(first + 1) == '#') {
    // RDKit✔️✔️:       // escaped char
    // RDKit✔️✔️:       if (start != first) {
    // RDKit✔️✔️:         res += std::string(start, first);
    // RDKit✔️✔️:       }
    // RDKit✔️✔️:       Iterator next = first + 2;
    // RDKit✔️✔️:       while (next != last && *next >= '0' && *next <= '9') {
    // RDKit✔️✔️:         ++next;
    // RDKit✔️✔️:       }
    // RDKit✔️✔️:       if (next == last || *next != ';') {
    // RDKit✔️✔️:         throw RDKit::SmilesParseException(
    // RDKit✔️✔️:             "failure parsing CXSMILES extensions: quoted block not terminated "
    // RDKit✔️✔️:             "with ';'");
    // RDKit✔️✔️:       }
    // RDKit✔️✔️:       if (next > first + 2) {
    // RDKit✔️✔️:         std::string blk = std::string(first + 2, next);
    // RDKit❗✔️:         res += (char)(std::atoi(blk.c_str()));
    // RDKit✔️✔️:       }
    // RDKit✔️✔️:       first = next + 1;
    // RDKit✔️✔️:       start = first;
    // RDKit✔️✔️:     } else {
    // RDKit✔️✔️:       ++first;
    // RDKit✔️✔️:     }
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   if (start != first) {
    // RDKit✔️✔️:     res += std::string(start, first);
    // RDKit✔️✔️:   }
    // RDKit✔️✔️:   return res;
    // RDKit✔️✔️: }
    // CK checks the signed int range before narrowing the escaped byte.
    // Behavior: counted source bytes remain counted bytes; escaped digit-only
    // signed-int conversion retains its low eight bits, including NUL and high
    // bytes. The distance > 2 guard keeps a final literal "&#" unchanged.
    // Complexity: one forward scan and amortized buffer growth, matching the
    // source; borrowed digit conversion removes its temporary blk allocation.
    let mut result = PropertyText::new();
    let mut segment_start = *cursor;
    while let Some(&byte) = text.get(*cursor) {
        if delimiters.contains(&byte) {
            break;
        }
        if byte == b'&' && text.len() - *cursor > 2 && text.get(*cursor + 1) == Some(&b'#') {
            result.extend_bytes(&text[segment_start..*cursor]);
            let entity_start = *cursor;
            let mut next = *cursor + 2;
            while text.get(next).is_some_and(u8::is_ascii_digit) {
                next += 1;
            }
            if text.get(next) != Some(&b';') {
                return Err(CxParseError::new(
                    entity_start,
                    "failure parsing CXSMILES extensions: quoted block not terminated with ';'",
                ));
            }
            if next > entity_start + 2 {
                let value = parse_decimal_u32(&text[entity_start + 2..next])
                    .and_then(|value| i32::try_from(value).map_err(|_| ()))
                    .map_err(|_| CxParseError::new(entity_start, "invalid CX character code"))?;
                result.push_byte(value as u8);
            }
            *cursor = next + 1;
            segment_start = *cursor;
        } else {
            *cursor += 1;
        }
    }
    result.extend_bytes(&text[segment_start..*cursor]);
    Ok(result)
}

pub(crate) fn expect_byte(
    text: &[u8],
    cursor: &mut usize,
    expected: u8,
) -> Result<(), CxParseError> {
    if text.get(*cursor) == Some(&expected) {
        *cursor += 1;
        Ok(())
    } else {
        Err(CxParseError::new(
            *cursor,
            format!("expected '{}', found CX syntax mismatch", expected as char),
        ))
    }
}

fn parse_decimal_u32(digits: &[u8]) -> Result<u32, ()> {
    // Only ASCII digits reach atoi in these CX helpers. Accumulate with
    // checked arithmetic in O(n) time and O(1) space, including leading zeros.
    if digits.is_empty() {
        return Err(());
    }
    digits.iter().try_fold(0_u32, |value, &byte| {
        if !byte.is_ascii_digit() {
            return Err(());
        }
        value
            .checked_mul(10)
            .and_then(|value| value.checked_add(u32::from(byte - b'0')))
            .ok_or(())
    })
}
