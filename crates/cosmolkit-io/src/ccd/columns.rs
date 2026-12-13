//! Biotite 2.0.0 text semantics for get_component. Gemmi's case-insensitive
//! lookup and decoding of nulls cannot supply this view of the same input.
//! Adapted from src/biotite/structure/io/pdbx/cif.py, © 2017 The Biotite contributors.

use std::{borrow::Cow, collections::HashMap, ops::Range};

pub(super) struct Columns {
    pub(super) row_count: usize,
    pub(super) mismatched_length: Option<usize>,
    pub(super) data: HashMap<String, Vec<String>>,
}

fn whitespace(c: char) -> bool {
    // Python str.isspace() includes the four ASCII information separators.
    c.is_whitespace() || matches!(c, '\u{1c}'..='\u{1f}')
}

/// Keep one copy of the input. Only the two requested categories of a
/// selected block are materialized, independently of Gemmi's token tables.
#[derive(Debug)]
pub(super) struct ComponentText {
    text: Box<str>,
    spans: Vec<Option<Range<usize>>>,
}

fn empty(line: &str) -> bool {
    // Biotite✔️✔️: def _is_empty(line: str) -> bool:
    // Biotite✔️✔️:     return len(line.strip()) == 0 or line[0] == "#"
    line.starts_with('#') || line.trim_matches(whitespace).is_empty()
}

fn category_name(line: &str) -> Option<&str> {
    // Biotite✔️✔️:     line = line.strip()
    // Biotite✔️✔️:     if line[0] != "_":
    // Biotite✔️✔️:         return None
    // Biotite✔️✔️:     else:
    // Biotite✔️✔️:         return line[1 : line.find(".")]
    // Biotite✔️✔️:
    let line = line.trim_matches(whitespace);
    let rest = line.strip_prefix('_')?;
    // Python's [: -1] removes the final character on a missing separator.
    Some(rest.split_once('.').map_or_else(
        || {
            rest.char_indices()
                .next_back()
                .map_or("", |(i, _)| &rest[..i])
        },
        |(name, _)| name,
    ))
}

fn loop_start(line: &str) -> bool {
    // Biotite✔️✔️:     return line.startswith("loop_")
    line.starts_with("loop_")
}

// str.splitlines() preserves internal empty lines and consumes CRLF together.
fn lines(text: &str) -> impl Iterator<Item = (usize, &str)> {
    let mut offset = 0;
    std::iter::from_fn(move || {
        let start = offset;
        let rest = text.get(start..).filter(|s| !s.is_empty())?;
        let end = rest
            .find([
                '\n', '\r', '\x0b', '\x0c', '\x1c', '\x1d', '\x1e', '\u{85}', '\u{2028}',
                '\u{2029}',
            ])
            .unwrap_or(rest.len());
        let tail = &rest[end..];
        offset = start
            + end
            + if tail.starts_with("\r\n") {
                2
            } else {
                tail.chars().next().map_or(0, char::len_utf8)
            };
        Some((start, &rest[..end]))
    })
}

impl ComponentText {
    pub(super) fn new(text: &str, names: &HashMap<String, usize>, count: usize) -> Self {
        // Biotite✔️✔️:     def deserialize(cls, text: str) -> Self:
        // Biotite✔️✔️:         lines = text.splitlines()
        // Biotite✔️✔️:         block_starts = []
        // Biotite✔️✔️:         block_names = []
        // Biotite✔️✔️:         for i, line in enumerate(lines):
        // Biotite✔️✔️:             if not _is_empty(line):
        // Biotite✔️✔️:                 data_block_name = _parse_data_block_name(line)
        // Biotite✔️✔️:                 if data_block_name is not None:
        // Biotite✔️✔️:                     block_starts.append(i)
        // Biotite✔️✔️:                     block_names.append(data_block_name)
        // Biotite✔️✔️:         return cls(
        // Biotite✔️✔️:             _create_element_dict(lines, block_names, block_starts)  # pyright: ignore[reportArgumentType]
        // Biotite✔️✔️:         )
        // Biotite✔️✔️:     if line.startswith("data_"):
        // Biotite✔️✔️:         return line[5:]
        // Biotite✔️✔️:     else:
        // Biotite✔️✔️:         return None
        // Biotite✔️✔️:     # Add exclusive stop to indices for easier slicing
        // Biotite✔️✔️:     element_starts.append(len(lines))
        // Biotite✔️✔️:     # Lazy deserialization
        // Biotite✔️✔️:     # -> keep as text for now and deserialize later if needed
        // Biotite✔️✔️:     return {
        // Biotite✔️✔️:         element_name: "\n".join(lines[element_starts[i] : element_starts[i + 1]]) + "\n"
        // Biotite✔️✔️:         for i, element_name in enumerate(element_names)
        // Biotite✔️✔️:     }
        // The ranges retain line boundaries without eagerly joining a string
        // for every block. The last occurrence of a B key replaces earlier ones.
        // Any header ends the previous range, even an unselected B-only key.
        let mut spans = vec![None; count];
        let mut previous: Option<(usize, usize)> = None;
        for (offset, line) in lines(text) {
            if let Some(name) = line.strip_prefix("data_") {
                if let Some((idx, start)) = previous {
                    spans[idx] = Some(start..offset);
                }
                previous = names.get(name).map(|&idx| (idx, offset));
            }
        }
        if let Some((idx, start)) = previous {
            spans[idx] = Some(start..text.len());
        }
        Self {
            text: text.into(),
            spans,
        }
    }

    pub(super) fn get(&self, index: usize) -> Option<&str> {
        self.text.get(self.spans.get(index)?.clone()?)
    }
}

pub(super) struct ComponentBlock<'a> {
    lines: Vec<&'a str>,
    categories: HashMap<&'a str, Range<usize>>,
}

impl<'a> ComponentBlock<'a> {
    pub(super) fn new(text: &'a str) -> Result<Self, String> {
        // Biotite✔️✔️:     def __getitem__(self, key: str) -> CIFBlock:
        // Biotite✔️✔️:         block = self._blocks[key]
        // Biotite✔️✔️:         if isinstance(block, str):
        // Biotite✔️✔️:             # Element is stored in serialized form
        // Biotite✔️✔️:             # -> must be deserialized first
        // Biotite✔️✔️:             try:
        // Biotite✔️✔️:                 block = CIFBlock.deserialize(block)
        // Biotite✔️✔️:             except Exception:
        // Biotite✔️✔️:                 raise DeserializationError(f"Failed to deserialize block '{key}'")
        // Biotite✔️✔️:             block.name = key
        // Biotite✔️✔️:             # Update with deserialized object
        // Biotite✔️❌:             self._blocks[key] = block
        // Selected block spans are indexed, but the block is scanned again
        // on repeat projections. No mutable dictionary cache is retained.
        // Biotite✔️✔️:         return block
        // Biotite✔️✔️:     def deserialize(cls, text: str) -> Self:
        // Biotite✔️✔️:         lines = text.splitlines()
        // Biotite✔️✔️:         current_category_name = None
        // Biotite✔️✔️:         category_starts = []
        // Biotite✔️✔️:         category_names = []
        // Biotite✔️✔️:         for i, line in enumerate(lines):
        // Biotite✔️✔️:             if not _is_empty(line):
        // Biotite✔️✔️:                 is_loop_in_line = _is_loop_start(line)
        // Biotite✔️✔️:                 category_name_in_line = _parse_category_name(line)
        // Biotite✔️✔️:                 if is_loop_in_line or (
        // Biotite✔️✔️:                     category_name_in_line != current_category_name
        // Biotite✔️✔️:                     and category_name_in_line is not None
        // Biotite✔️✔️:                 ):
        // Biotite✔️✔️:                     # Track the new category
        // Biotite✔️✔️:                     if is_loop_in_line:
        // Biotite✔️✔️:                         # In case of lines with "loop_" the category is
        // Biotite✔️✔️:                         # in the next line
        // Biotite✔️✔️:                         category_name_in_line = _parse_category_name(lines[i + 1])
        // Biotite✔️✔️:                     current_category_name = category_name_in_line
        // Biotite✔️✔️:                     category_starts.append(i)
        // Biotite✔️✔️:                     category_names.append(current_category_name)
        // Biotite✔️✔️:         return cls(
        // Biotite✔️✔️:             _create_element_dict(lines, category_names, category_starts)  # pyright: ignore[reportArgumentType]
        // Biotite✔️✔️:         )
        // The serialized categories use the same line ranges as the block
        // index. A later category with the same spelling replaces its range.
        let lines: Vec<_> = lines(text).map(|(_, line)| line).collect();
        let mut categories = HashMap::new();
        let mut current = None;
        let mut start = 0;
        for (i, &line) in lines.iter().enumerate() {
            if empty(line) {
                continue;
            }
            let mut name = category_name(line);
            if loop_start(line) {
                let next = lines
                    .get(i + 1)
                    .filter(|s| !s.trim_matches(whitespace).is_empty())
                    .ok_or_else(|| {
                        let key = lines
                            .first()
                            .and_then(|s| s.strip_prefix("data_"))
                            .unwrap_or_default();
                        format!("Failed to deserialize block '{key}'")
                    })?;
                name = category_name(next);
            } else if name.is_none() || name == current {
                continue;
            }
            if let Some(prev) = current {
                categories.insert(prev, start..i);
            }
            current = name;
            start = i;
        }
        if let Some(prev) = current {
            categories.insert(prev, start..lines.len());
        }
        Ok(Self { lines, categories })
    }

    pub(super) fn category(&self, key: &str) -> Result<Option<Columns>, String> {
        // Biotite✔️✔️:     def __getitem__(self, key: str) -> CIFCategory:
        // Biotite✔️✔️:         category = self._categories[key]
        // Biotite✔️✔️:         if isinstance(category, str):
        // Biotite✔️✔️:             # Element is stored in serialized form
        // Biotite✔️✔️:             # -> must be deserialized first
        // Biotite✔️✔️:             try:
        // Biotite✔️✔️:                 category = CIFCategory.deserialize(category)
        // Biotite✔️✔️:             except Exception:
        // Biotite✔️✔️:                 raise DeserializationError(f"Failed to deserialize category '{key}'")
        // Biotite✔️✔️:             # Update with deserialized object
        // Biotite✔️❌:             self._categories[key] = category
        // Each projection consumes its two categories once. Further projections
        // rebuild those columns, keeping memory bounded across a full dictionary.
        // Biotite✔️✔️:         return category
        // Biotite✔️✔️:     def deserialize(cls, text: str) -> Self:
        // Biotite✔️✔️:         lines = [line.strip() for line in text.splitlines() if not _is_empty(line)]
        // Biotite✔️✔️:
        // Biotite✔️✔️:         if _is_loop_start(lines[0]):
        // Biotite✔️✔️:             is_looped = True
        // Biotite✔️✔️:             lines.pop(0)
        // Biotite✔️✔️:         else:
        // Biotite✔️✔️:             is_looped = False
        // Biotite✔️✔️:
        // Biotite✔️✔️:         category_name = _parse_category_name(lines[0])
        // Biotite✔️✔️:         if category_name is None:
        // Biotite✔️✔️:             raise DeserializationError("Failed to parse category name")
        // Biotite✔️✔️:
        // Biotite✔️✔️:         lines = _to_single(lines)
        // Biotite✔️✔️:         if is_looped:
        // Biotite✔️✔️:             category_dict = CIFCategory._deserialize_looped(lines)
        // Biotite✔️✔️:         else:
        // Biotite✔️✔️:             category_dict = CIFCategory._deserialize_single(lines)
        // Biotite✔️✔️:         return cls(category_dict, category_name)
        let Some(range) = self.categories.get(key) else {
            return Ok(None);
        };
        let error = || format!("Failed to deserialize category '{key}'");
        let mut input = self.lines[range.clone()]
            .iter()
            .copied()
            .filter(|line| !empty(line))
            .map(|s| s.trim_matches(whitespace))
            .peekable();
        let looped = input.next_if(|line| loop_start(line)).is_some();
        input
            .peek()
            .and_then(|line| category_name(line))
            .ok_or_else(error)?;
        let lines = to_single(input);
        if looped {
            looped_columns(&lines)
        } else {
            single_columns(&lines)
        }
        .map(Some)
        .ok_or_else(error)
    }
}

fn to_single<'a>(lines: impl Iterator<Item = &'a str>) -> Vec<Cow<'a, str>> {
    // Biotite✔️✔️:     processed_lines = []
    // Biotite✔️✔️:     in_multi_line = False
    // Biotite✔️✔️:     mutli_line_value = []
    // Biotite✔️✔️:     for line in lines:
    // Biotite✔️✔️:         # Multiline value are enclosed by ';' at the start of the beginning and end line
    // Biotite✔️✔️:         if line[0] == ";":
    // Biotite✔️✔️:             if not in_multi_line:
    // Biotite✔️✔️:                 # Start of multiline value
    // Biotite✔️✔️:                 in_multi_line = True
    // Biotite✔️✔️:                 mutli_line_value.append(line)
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 # End of multiline value
    // Biotite✔️✔️:                 in_multi_line = False
    // Biotite✔️✔️:                 # The current line contains only the end character ';'
    // Biotite✔️✔️:                 # Hence this line is not added to the processed lines
    // Biotite✔️✔️:                 processed_lines.append("\n".join(mutli_line_value))
    // Biotite✔️✔️:                 mutli_line_value = []
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             if in_multi_line:
    // Biotite✔️✔️:                 mutli_line_value.append(line)
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 processed_lines.append(line)
    // Biotite✔️✔️:     return processed_lines
    let mut result = Vec::new();
    let mut multi = None::<String>;
    for line in lines {
        if line.starts_with(';') {
            if let Some(value) = multi.take() {
                result.push(Cow::Owned(value));
            } else {
                multi = Some(line.to_owned());
            }
        } else if let Some(value) = multi.as_mut() {
            value.push('\n');
            value.push_str(line);
        } else {
            result.push(Cow::Borrowed(line));
        }
    }
    result
}

fn fields(mut line: &str) -> Vec<&str> {
    // Biotite✔️✔️:     # Special case of multiline value, where the line starts with ';'
    // Biotite✔️✔️:     if line[0] == ";":
    // Biotite✔️✔️:         yield line[1:]
    // Biotite✔️✔️:     elif "'" in line or '"' in line:
    // Biotite✔️✔️:         # Quoted values in the line
    // Biotite✔️✔️:         while line:
    // Biotite✔️✔️:             # Strip leading whitespace(s)
    // Biotite✔️✔️:             stripped_line = line.lstrip()
    // Biotite✔️✔️:             # Split the line on whitespace
    // Biotite✔️✔️:             word, _, line = stripped_line.partition(" ")
    // Biotite✔️✔️:             # Handle the case where the word start with a quote
    // Biotite✔️✔️:             if word.startswith(("'", '"')):
    // Biotite✔️✔️:                 # Set the separator to the quote found
    // Biotite✔️✔️:                 separator = word[0]
    // Biotite✔️✔️:                 # Handle the case of a quoted word without space
    // Biotite✔️✔️:                 if word.endswith(separator) and len(word) > 1:
    // Biotite✔️✔️:                     # Yield the word without the opening and closing quotes
    // Biotite✔️✔️:                     yield word[1:-1]
    // Biotite✔️✔️:                     continue
    // Biotite✔️✔️:                 # split the word on the separator
    // Biotite✔️✔️:                 word, _, line = stripped_line[1:].partition(separator)
    // Biotite✔️✔️:
    // Biotite✔️✔️:             yield word
    // Biotite✔️✔️:     else:
    // Biotite✔️✔️:         # No quoted values in the line -> simple whitespace split
    // Biotite✔️✔️:         for line in line.split():
    // Biotite✔️✔️:             yield line
    if let Some(value) = line.strip_prefix(';') {
        return vec![value];
    }
    if !line.contains(['\'', '"']) {
        return line.split(whitespace).filter(|s| !s.is_empty()).collect();
    }
    let mut words = Vec::new();
    while !line.is_empty() {
        let stripped = line.trim_start_matches(whitespace);
        let (mut word, remaining) = stripped.split_once(' ').unwrap_or((stripped, ""));
        line = remaining;
        if word.starts_with(['\'', '"']) {
            let delim = word.as_bytes()[0] as char;
            if word.len() > 1 && word.ends_with(delim) {
                words.push(&word[1..word.len() - 1]);
                continue;
            }
            (word, line) = stripped[1..]
                .split_once(delim)
                .unwrap_or((&stripped[1..], ""));
        }
        words.push(word);
    }
    words
}

fn single_columns(lines: &[Cow<'_, str>]) -> Option<Columns> {
    // Biotite✔️✔️:         category_dict = {}
    // Biotite✔️✔️:         line_i = 0
    // Biotite✔️✔️:         while line_i < len(lines):
    // Biotite✔️✔️:             line = lines[line_i]
    // Biotite✔️✔️:             parts = list(_split_one_line(line))
    // Biotite✔️✔️:             if len(parts) == 2:
    // Biotite✔️✔️:                 # Standard case -> name and value in one line
    // Biotite✔️✔️:                 name_part, value_part = parts
    // Biotite✔️✔️:                 line_i += 1
    // Biotite✔️✔️:             elif len(parts) == 1:
    // Biotite✔️✔️:                 # Value is a multiline value on the next line
    // Biotite✔️✔️:                 name_part = parts[0]
    // Biotite✔️✔️:                 parts = list(_split_one_line(lines[line_i + 1]))
    // Biotite✔️✔️:                 if len(parts) == 1:
    // Biotite✔️✔️:                     value_part = parts[0]
    // Biotite✔️✔️:                 else:
    // Biotite✔️✔️:                     raise DeserializationError(f"Failed to parse line '{line}'")
    // Biotite✔️✔️:                 line_i += 2
    // Biotite✔️✔️:             elif len(parts) == 0:
    // Biotite✔️✔️:                 raise DeserializationError("Empty line within category")
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 raise DeserializationError(f"Failed to parse line '{line}'")
    // Biotite✔️✔️:             category_dict[name_part.split(".")[1]] = CIFColumn(value_part)
    // Biotite✔️✔️:         return category_dict
    let mut result = HashMap::new();
    let mut input = lines.iter();
    while let Some(line) = input.next() {
        let tokens = fields(line);
        let (name, value) = match tokens.as_slice() {
            &[name, value] => (name, value),
            &[name] => match fields(input.next()?).as_slice() {
                &[value] => (name, value),
                _ => return None,
            },
            _ => return None,
        };
        result.insert(
            name.split('.').nth(1)?.to_owned(),
            vec![value.trim_end_matches('\0').to_owned()],
        );
    }
    Some(Columns {
        row_count: 1,
        mismatched_length: None,
        data: result,
    })
}

fn looped_columns(lines: &[Cow<'_, str>]) -> Option<Columns> {
    // Biotite✔️✔️:         category_dict = {}
    // Biotite✔️✔️:         column_names = []
    // Biotite✔️✔️:         i = 0
    // Biotite✔️✔️:         for key_line in lines:
    // Biotite✔️✔️:             key_line = key_line.strip()
    // Biotite✔️✔️:             if key_line[0] == "_":
    // Biotite✔️✔️:                 # Key line
    // Biotite✔️✔️:                 key = key_line.split(".")[1]
    // Biotite✔️✔️:                 column_names.append(key)
    // Biotite✔️✔️:                 category_dict[key] = []
    // Biotite✔️✔️:                 i += 1
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 break
    // Biotite✔️✔️:
    // Biotite✔️✔️:         data_lines = lines[i:]
    // Biotite✔️✔️:         # Rows may be split over multiple lines -> do not rely on
    // Biotite✔️✔️:         # row-line-alignment at all and simply cycle through columns
    // Biotite✔️✔️:         column_indices = itertools.cycle(range(len(column_names)))
    // Biotite✔️✔️:         for data_line in data_lines:
    // Biotite✔️✔️:             values = _split_one_line(data_line)
    // Biotite✔️✔️:             for val in values:
    // Biotite✔️✔️:                 column_index = next(column_indices)
    // Biotite✔️✔️:                 column_name = column_names[column_index]
    // Biotite✔️✔️:                 category_dict[column_name].append(val)
    // Biotite✔️✔️:
    // Biotite✔️✔️:         # Check if all columns have the same length
    // Biotite✔️✔️:         # Otherwise, this would indicate a parsing error or an invalid CIF file
    // Biotite✔️✔️:         column_index = next(column_indices)
    // Biotite✔️✔️:         if column_index != 0:
    // Biotite✔️✔️:             raise DeserializationError(
    // Biotite✔️✔️:                 "Category contains columns with different lengths"
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:
    // Biotite✔️✔️:         for key, column in category_dict.items():
    // Biotite✔️✔️:             category_dict[key] = CIFColumn(column)
    // Biotite✔️✔️:         return category_dict
    // The vector avoids hashing the same field name for each row.
    let mut names = Vec::new();
    let mut columns = Vec::new();
    let mut ids = HashMap::new();
    for line in lines.iter().take_while(|l| l.trim().starts_with('_')) {
        let name = line.trim().split('.').nth(1)?;
        names.push(*ids.entry(name).or_insert_with(|| {
            columns.push(Vec::new());
            columns.len() - 1
        }));
    }
    if names.is_empty() {
        return None;
    }
    let mut position = 0;
    for line in &lines[names.len()..] {
        for value in fields(line) {
            // NumPy Unicode scalars strip trailing zero padding before masking.
            columns[names[position]].push(value.trim_end_matches('\0').to_owned());
            position = (position + 1) % names.len();
        }
    }
    if position != 0 || columns.iter().any(Vec::is_empty) {
        return None;
    }
    // Biotite✔️✔️:             self._row_count = len(next(iter(self.values())))
    // Capture the first column before discarding insertion order. Distinct
    // tags can collapse to a shared field after split(".")[1].
    Some(Columns {
        row_count: columns[0].len(),
        mismatched_length: columns
            .iter()
            .map(Vec::len)
            .find(|&n| n != columns[0].len()),
        data: ids
            .into_iter()
            .map(|(key, i)| (key.to_owned(), std::mem::take(&mut columns[i])))
            .collect(),
    })
}
