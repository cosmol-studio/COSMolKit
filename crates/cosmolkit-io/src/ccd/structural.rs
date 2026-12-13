//! Biotite 2.0.0 (67df9a418908a21f727ffd2d65a3897489e10ed7), adapted
//! from get_component and its helpers. Copyright 2017, The Biotite contributors.
//! Python line numbers refer to src/biotite/structure and its io/pdbx directory.
//! Rust bond references point to src/rust/structure/bonds.rs.

use super::{
    columns::{Columns, ComponentBlock},
    numeric::numeric_text,
};
use cosmolkit_bio::BioAtomId;
pub use cosmolkit_bio::{CcdComponent, CcdComponentAtom, CcdComponentBond, CcdComponentBondType};

/// Options for structural extraction from an original text CIF block.
#[derive(Clone, Debug, PartialEq, Eq, cosmolkit_macros::Configuration)]
#[configuration(scalar)]
pub struct CcdComponentParams {
    /// Prefer ideal coordinates. If false, try the model coordinates first.
    pub use_ideal_coord: bool,
    /// Retain only exact matches in the atom and bond component ID columns.
    pub res_name: Option<String>,
    /// Allow masked values in the fallback coordinate set as NaN.
    pub allow_missing_coord: bool,
}

impl CcdComponentParams {
    /// Choose a preferred coordinate set, optional residue filter and fallback policy.
    pub fn new(use_ideal_coord: bool, res_name: Option<String>, allow_missing_coord: bool) -> Self {
        Self {
            use_ideal_coord,
            res_name,
            allow_missing_coord,
        }
    }
}

impl Default for CcdComponentParams {
    fn default() -> Self {
        // Biotite convert.py 1347-1353
        // Biotite✔️✔️: def get_component(
        // Biotite✔️✔️:     pdbx_file: _PDBxFile,
        // Biotite✔️✔️:     data_block: str | None = None,
        // Biotite✔️✔️:     use_ideal_coord: bool = True,
        // Biotite✔️✔️:     res_name: str | None = None,
        // Biotite✔️✔️:     allow_missing_coord: bool = False,
        // Biotite✔️✔️: ) -> AtomArray[Any]:
        Self::new(true, None, false)
    }
}

/// Failure category of the structural projection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CcdComponentErrorKind {
    InvalidFile,
    Deserialization,
    Key,
    Index,
    Value,
    Overflow,
}

/// A source failure and any warnings issued before reaching it.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[error("{message}")]
pub struct CcdComponentError {
    pub kind: CcdComponentErrorKind,
    pub message: String,
    pub warnings: Vec<String>,
}

use CcdComponentErrorKind as Kind;
type Error = CcdComponentError;

impl CcdComponentError {
    fn new(kind: Kind, message: impl Into<String>) -> Self {
        Self {
            kind,
            message: message.into(),
            warnings: Vec::new(),
        }
    }

    /// A Gemmi header may have a different spelling under the text CIF reader.
    pub(super) fn missing_block(name: &str) -> Self {
        Self::new(Kind::Key, quoted(name))
    }

    fn deserialization(message: String) -> Self {
        Self::new(Kind::Deserialization, message)
    }
}

// Python KeyError and NumPy scalar diagnostics quote field values using repr().
pub(super) fn quoted(text: &str) -> String {
    use std::fmt::Write;
    let quote = if text.contains('\'') && !text.contains('"') {
        '"'
    } else {
        '\''
    };
    let mut out = String::with_capacity(text.len() + 2);
    out.push(quote);
    for c in text.chars() {
        match c {
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\\' => out.push_str("\\\\"),
            c if c == quote => {
                out.push('\\');
                out.push(c);
            }
            c if !printable(c) => {
                if u32::from(c) < 256 {
                    let _ = write!(out, "\\x{:02x}", u32::from(c));
                } else if u32::from(c) <= 0xffff {
                    let _ = write!(out, "\\u{:04x}", u32::from(c));
                } else {
                    let _ = write!(out, "\\U{:08x}", u32::from(c));
                }
            }
            c => out.push(c),
        }
    }
    out.push(quote);
    out
}

fn column<'a>(columns: &'a Columns, key: &str) -> Result<&'a [String], Error> {
    // Biotite cif.py 434-435
    // Biotite✔️✔️:     def __getitem__(self, key: str) -> CIFColumn:
    // Biotite✔️✔️:         return self._columns[key]
    columns
        .data
        .get(key)
        .map(Vec::as_slice)
        .ok_or_else(|| Error::new(Kind::Key, quoted(key)))
}

fn filter(columns: &mut Columns, name: &str) -> Result<(), Error> {
    // Biotite convert.py 146-167
    // Biotite✔️✔️: def _filter(
    // Biotite✔️✔️:     category: _Category,
    // Biotite✔️✔️:     index: NDArray1[Any, np.integer] | NDArray1[Any, np.bool_] | slice,
    // Biotite✔️✔️: ) -> _Category:
    // Biotite✔️✔️:     """
    // Biotite✔️✔️:     Reduce the given category to the values selected by the given index,
    // Biotite✔️✔️:     """
    // Biotite✔️✔️:     # The subcomponent classes are dispatched at runtime by the CIF/BinaryCIF flavour
    // Biotite✔️✔️:     # pyright cannot unify the union calls so we drop to `Any`
    // Biotite✔️✔️:     Category: Any = type(category)
    // Biotite✔️✔️:     Column: Any = Category.subcomponent_class()
    // Biotite✔️✔️:     Data: Any = Column.subcomponent_class()
    // Biotite✔️✔️:
    // Biotite✔️✔️:     return Category(
    // Biotite✔️✔️:         {
    // Biotite✔️✔️:             key: Column(
    // Biotite✔️✔️:                 Data(column.data.array[index]),
    // Biotite✔️✔️:                 (Data(column.mask.array[index]) if column.mask is not None else None),
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:             for key, column in category.items()
    // Biotite✔️✔️:         }
    // Biotite✔️✔️:     )
    // Biotite cif.py 70-79, 1158-1163
    // Biotite✔️✔️:     def __init__(
    // Biotite✔️✔️:         self,
    // Biotite✔️✔️:         array: NDArray1[Any, Any] | Sequence[Any] | int | float | str,
    // Biotite✔️✔️:         dtype: np.dtype | type | str | None = None,
    // Biotite✔️✔️:     ) -> None:
    // Biotite✔️✔️:         self._array = _arrayfy(array)
    // Biotite✔️✔️:         if np.issubdtype(self._array.dtype, np.object_):
    // Biotite✔️✔️:             raise ValueError("Object arrays are not supported")
    // Biotite✔️✔️:         if dtype is not None:
    // Biotite✔️✔️:             self._array = self._array.astype(dtype)
    // Biotite✔️✔️: def _arrayfy(data: Any) -> NDArray1[Any, Any]:
    // Biotite✔️✔️:     if not isinstance(data, (Sequence, np.ndarray)) or isinstance(data, str):
    // Biotite✔️✔️:         data = [data]
    // Biotite✔️✔️:     elif len(data) == 0:
    // Biotite✔️✔️:         raise ValueError("Array must contain at least one element")
    // Biotite✔️✔️:     return np.asarray(data)
    // A selected column has to construct CIFData before the caller can check
    // row_count. Empty selections therefore raise ValueError in _arrayfy.
    // Each column owns its decoded tokens, including the mask markers. Retain
    // them in order using the same row mask without cloning all the strings.
    let selected: Vec<bool> = column(columns, "comp_id")?
        .iter()
        .map(|s| s == name)
        .collect();
    let mismatch = |size: usize| {
        Error::new(
            Kind::Index,
            format!(
                "boolean index did not match indexed array along axis 0; size of axis is {size} but size of corresponding boolean axis is {}",
                selected.len()
            ),
        )
    };
    if columns.row_count != selected.len() {
        return Err(mismatch(columns.row_count));
    }
    let kept = selected.iter().filter(|&&yes| yes).count();
    if kept == 0 {
        return Err(Error::new(
            Kind::Value,
            "Array must contain at least one element",
        ));
    }
    if let Some(size) = columns.mismatched_length {
        return Err(mismatch(size));
    }
    for values in columns.data.values_mut() {
        let mut mask = selected.iter();
        values.retain(|_| mask.next() == Some(&true));
    }
    columns.row_count = kept;
    Ok(())
}

fn masked(text: &str) -> bool {
    // Biotite cif.py 150-160
    // Biotite✔️✔️:         if not isinstance(data, CIFData):
    // Biotite✔️✔️:             data = CIFData(data, str)
    // Biotite✔️✔️:         if mask is None:
    // Biotite✔️✔️:             mask = np.full(len(data), MaskValue.PRESENT, dtype=np.uint8)
    // Biotite✔️✔️:             mask[data.array == "."] = MaskValue.INAPPLICABLE
    // Biotite✔️✔️:             mask[data.array == "?"] = MaskValue.MISSING
    // Biotite✔️✔️:             if np.all(mask == MaskValue.PRESENT):
    // Biotite✔️✔️:                 # No mask required
    // Biotite✔️✔️:                 mask = None
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 mask = CIFData(mask)
    // CIFColumn receives already unquoted text, so even quoted punctuation
    // is masked. The two markers can be tested directly without a mask array.
    matches!(text, "." | "?")
}

fn charge(text: &str) -> Result<i64, Error> {
    // Biotite cif.py 243-244, 262-273
    // Biotite✔️✔️:         if self._mask is None:
    // Biotite✔️✔️:             return self._data.array.astype(dtype, copy=False)
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             # Array needs to be converted, but masked values are
    // Biotite✔️✔️:             # not necessarily convertible
    // Biotite✔️✔️:             # (e.g. '.' cannot be converted to int)
    // Biotite✔️✔️:             if masked_value is None:
    // Biotite✔️✔️:                 array = np.zeros(len(self._data), dtype=dtype)
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 array = np.full(len(self._data), masked_value, dtype=dtype)
    // Biotite✔️✔️:
    // Biotite✔️✔️:             present_mask = self._mask.array == MaskValue.PRESENT
    // Biotite✔️✔️:             array[present_mask] = self._data.array[present_mask].astype(dtype)
    // Biotite✔️✔️:             return array
    // NumPy 2.5.3 arraytypes.c.src 194-206
    // NumPy❗✔️: static @type@
    // NumPy❗✔️: MyPyLong_As@Type@ (PyObject *obj)
    // NumPy❗✔️: {
    // NumPy❗✔️:     @type@ ret;
    // NumPy❗✔️:     PyObject *num = PyNumber_Long(obj);
    // NumPy❗✔️:
    // NumPy❗✔️:     if (num == NULL) {
    // NumPy❗✔️:         return -1;
    // NumPy❗✔️:     }
    // NumPy❗✔️:     ret = PyLong_As@Type@(num);
    // NumPy❗✔️:     Py_DECREF(num);
    // NumPy❗✔️:     return ret;
    // NumPy❗✔️: }
    if masked(text) {
        return Ok(0);
    }
    // NumPy 2.5.3 on the pinned LP64 host uses PyNumber_Long followed by
    // checked conversion to a C long. Validate the entire decimal spelling
    // before reporting overflow. Signs and separators do not count as digits.
    if let Some(number) = numeric_text(text) {
        let digits = number.strip_prefix(['+', '-']).unwrap_or(&number);
        if !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) {
            if digits.len() > 4300 {
                return Err(Error::new(
                    Kind::Value,
                    format!(
                        "Exceeds the limit (4300 digits) for integer string conversion: value has {} digits; use sys.set_int_max_str_digits() to increase the limit",
                        digits.len()
                    ),
                ));
            }
            return number.parse().map_err(|_| {
                Error::new(Kind::Overflow, "Python int too large to convert to C long")
            });
        }
    }
    let value = format!("np.str_({})", quoted(text))
        .chars()
        .take(200)
        .collect::<String>();
    Err(Error::new(
        Kind::Value,
        format!("invalid literal for int() with base 10: {value}"),
    ))
}

fn atoms(columns: &mut Columns) -> Result<Vec<CcdComponentAtom>, Error> {
    // Biotite convert.py 1442-1448
    // Biotite✔️✔️:     array = AtomArray(atom_category.row_count)
    // Biotite✔️✔️:
    // Biotite✔️✔️:     array.set_annotation("hetero", np.full(len(atom_category["comp_id"]), True))
    // Biotite✔️✔️:     array.set_annotation("res_name", atom_category["comp_id"].as_array(str))
    // Biotite✔️✔️:     array.set_annotation("atom_name", atom_category["atom_id"].as_array(str))
    // Biotite✔️✔️:     array.set_annotation("element", atom_category["type_symbol"].as_array(str))
    // Biotite✔️✔️:     array.set_annotation("charge", atom_category["charge"].as_array(int, 0))
    // Biotite atoms.py 63-78, 133-134, 194-206, 726-731
    // Biotite✔️✔️:     def __init__(self, length: int) -> None:
    // Biotite✔️✔️:         """
    // Biotite✔️✔️:         Create the annotation arrays
    // Biotite✔️✔️:         """
    // Biotite✔️✔️:         self._annot = {}
    // Biotite✔️✔️:         self._array_length = length
    // Biotite✔️✔️:         self._coord = None
    // Biotite✔️✔️:         self._bonds = None
    // Biotite✔️✔️:         self._box = None
    // Biotite✔️✔️:         self.add_annotation("chain_id", dtype="U4")
    // Biotite✔️✔️:         self.add_annotation("res_id", dtype=int)
    // Biotite✔️✔️:         self.add_annotation("ins_code", dtype="U1")
    // Biotite✔️✔️:         self.add_annotation("res_name", dtype="U5")
    // Biotite✔️✔️:         self.add_annotation("hetero", dtype=bool)
    // Biotite✔️✔️:         self.add_annotation("atom_name", dtype="U6")
    // Biotite✔️✔️:         self.add_annotation("element", dtype="U2")
    // Biotite✔️✔️:         if category not in self._annot:
    // Biotite✔️✔️:             self._annot[str(category)] = np.zeros(self._array_length, dtype=dtype)
    // Biotite✔️✔️:         array = np.asarray(array)
    // Biotite✔️✔️:         if len(array) != self._array_length:
    // Biotite✔️✔️:             raise IndexError(
    // Biotite✔️✔️:                 f"Expected array length {self._array_length}, but got {len(array)}"
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:         if category in self._annot:
    // Biotite✔️✔️:             # If the annotation already exists, find the compatible dtype
    // Biotite✔️✔️:             self._annot[category] = array.astype(
    // Biotite✔️✔️:                 dtype=np.promote_types(self._annot[category].dtype, array.dtype),
    // Biotite✔️✔️:                 copy=False,
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             self._annot[category] = array
    // Biotite✔️✔️:     def __init__(self, length: int) -> None:
    // Biotite✔️✔️:         super().__init__(length)
    // Biotite✔️✔️:         if length is None:
    // Biotite✔️✔️:             self._coord = None
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             self._coord = np.full((length, 3), np.nan, dtype=np.float32)
    // Biotite cif.py 246-260
    // Biotite✔️✔️:         elif np.issubdtype(dtype, np.str_):
    // Biotite✔️✔️:             # Limit float precision to 3 decimals
    // Biotite✔️✔️:             if np.issubdtype(self._data.array.dtype, np.floating):
    // Biotite✔️✔️:                 array = np.array([f"{e:.3f}" for e in self._data.array], dtype=dtype)
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 # Copy, as otherwise original data would be overwritten
    // Biotite✔️✔️:                 # with mask values
    // Biotite✔️✔️:                 array = self._data.array.astype(dtype, copy=True)
    // Biotite✔️✔️:             if masked_value is None:
    // Biotite✔️✔️:                 array[self._mask.array == MaskValue.INAPPLICABLE] = "."
    // Biotite✔️✔️:                 array[self._mask.array == MaskValue.MISSING] = "?"
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 array[self._mask.array == MaskValue.INAPPLICABLE] = masked_value
    // Biotite✔️✔️:                 array[self._mask.array == MaskValue.MISSING] = masked_value
    // Biotite✔️✔️:             return array
    // Move promoted string annotations without narrowing to PDB widths.
    // Text as_array restores both mask markers. Check each annotation before
    // looking up the next key, including columns aliased by split(".")[1].
    let n = columns.row_count;
    let check = |size: usize| {
        if size == n {
            Ok(())
        } else {
            Err(Error::new(
                Kind::Index,
                format!("Expected array length {n}, but got {size}"),
            ))
        }
    };
    let mut take = |key: &str| -> Result<Vec<String>, Error> {
        let values = columns
            .data
            .remove(key)
            .ok_or_else(|| Error::new(Kind::Key, quoted(key)))?;
        check(values.len())?;
        Ok(values)
    };
    let residues = take("comp_id")?;
    let names = take("atom_id")?;
    let elements = take("type_symbol")?;
    let charges = column(columns, "charge")?
        .iter()
        .map(|s| charge(s))
        .collect::<Result<Vec<_>, _>>()?;
    check(charges.len())?;
    Ok(residues
        .into_iter()
        .zip(names)
        .zip(elements)
        .zip(charges)
        .map(
            |(((res_name, atom_name), element), charge)| CcdComponentAtom {
                chain_id: String::new(),
                res_id: 0,
                ins_code: String::new(),
                res_name,
                hetero: true,
                atom_name,
                element,
                charge,
            },
        )
        .collect())
}

const IDEAL: [&str; 3] = [
    "pdbx_model_Cartn_x_ideal",
    "pdbx_model_Cartn_y_ideal",
    "pdbx_model_Cartn_z_ideal",
];
const MODEL: [&str; 3] = ["model_Cartn_x", "model_Cartn_y", "model_Cartn_z"];

fn coordinate_array(
    columns: &Columns,
    fields: [&str; 3],
    allow_missing: bool,
    warnings: &mut Vec<String>,
) -> Result<Vec<[f32; 3]>, Error> {
    // Biotite convert.py 1508-1524
    // Biotite✔️✔️: def _parse_component_coordinates(
    // Biotite✔️✔️:     coord_columns: list[_Column], allow_missing: bool = False
    // Biotite✔️✔️: ) -> NDArray2[Any, XYZ, np.floating]:
    // Biotite✔️✔️:     coord = np.zeros((len(coord_columns[0]), 3), dtype=np.float32)
    // Biotite✔️✔️:     for i, column in enumerate(coord_columns):
    // Biotite✔️✔️:         if column.mask is not None and column.mask.array.any():
    // Biotite✔️✔️:             if allow_missing:
    // Biotite✔️✔️:                 warnings.warn(
    // Biotite✔️✔️:                     "Missing coordinates for some atoms. Those will be set to nan",
    // Biotite✔️✔️:                     UserWarning,
    // Biotite✔️✔️:                 )
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 raise ValueError(
    // Biotite✔️✔️:                     "Missing coordinates for some atoms",
    // Biotite✔️✔️:                 )
    // Biotite✔️✔️:         coord[:, i] = column.as_array(np.float32, masked_value=np.nan)
    // Biotite✔️✔️:     return coord  # pyright: ignore[reportReturnType]
    // Biotite atoms.py 360-366, 373-379
    // Biotite✔️✔️:         if attr == "coord":
    // Biotite✔️✔️:             if not isinstance(value, np.ndarray):
    // Biotite✔️✔️:                 raise TypeError("Value must be ndarray of floats")
    // Biotite✔️✔️:             if isinstance(self, AtomArray):
    // Biotite✔️✔️:                 if value.ndim != 2:
    // Biotite✔️✔️:                     raise ValueError(
    // Biotite✔️✔️:                         "A 2-dimensional ndarray is expected for an AtomArray"
    // Biotite✔️✔️:             if value.shape[-2] != self._array_length:
    // Biotite✔️✔️:                 raise ValueError(
    // Biotite✔️✔️:                     f"Expected array length {self._array_length}, but got {len(value)}"
    // Biotite✔️✔️:                 )
    // Biotite✔️✔️:             if value.shape[-1] != 3:
    // Biotite✔️✔️:                 raise TypeError("Expected 3 coordinates for each atom")
    // Biotite✔️✔️:             super().__setattr__("_coord", value.astype(np.float32, copy=False))
    // Resolve all keys before inspecting any mask. A failed read must never
    // leave axes from one set in the next. Check assignment shape after casting.
    let [x, y, z] = fields;
    let data = [
        column(columns, x)?,
        column(columns, y)?,
        column(columns, z)?,
    ];
    let mut coord = vec![[0.0; 3]; data[0].len()];
    for (axis, values) in data.into_iter().enumerate() {
        if values.iter().any(|s| masked(s)) {
            if !allow_missing {
                return Err(Error::new(
                    Kind::Value,
                    "Missing coordinates for some atoms",
                ));
            }
            warnings.push("Missing coordinates for some atoms. Those will be set to nan".into());
        }
        let cast = cast_axis(values, warnings)?;
        if values.len() != coord.len() && values.len() != 1 {
            return Err(Error::new(
                Kind::Value,
                format!(
                    "could not broadcast input array from shape ({},) into shape ({},)",
                    values.len(),
                    coord.len()
                ),
            ));
        }
        for (row, value) in coord.iter_mut().zip(cast.iter().copied().cycle()) {
            row[axis] = value;
        }
    }
    if coord.len() != columns.row_count {
        return Err(Error::new(
            Kind::Value,
            format!(
                "Expected array length {}, but got {}",
                columns.row_count,
                coord.len()
            ),
        ));
    }
    Ok(coord)
}

fn cast_axis(values: &[String], warnings: &mut Vec<String>) -> Result<Vec<f32>, Error> {
    // Biotite cif.py 243-244, 262-273
    // Biotite✔️✔️:         if self._mask is None:
    // Biotite✔️✔️:             return self._data.array.astype(dtype, copy=False)
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             # Array needs to be converted, but masked values are
    // Biotite✔️✔️:             # not necessarily convertible
    // Biotite✔️✔️:             # (e.g. '.' cannot be converted to int)
    // Biotite✔️✔️:             if masked_value is None:
    // Biotite✔️✔️:                 array = np.zeros(len(self._data), dtype=dtype)
    // Biotite✔️✔️:             else:
    // Biotite✔️✔️:                 array = np.full(len(self._data), masked_value, dtype=dtype)
    // Biotite✔️✔️:
    // Biotite✔️✔️:             present_mask = self._mask.array == MaskValue.PRESENT
    // Biotite✔️✔️:             array[present_mask] = self._data.array[present_mask].astype(dtype)
    // Biotite✔️✔️:             return array
    // NumPy 2.5.3 arraytypes.c.src 104-137
    // NumPy❗✔️: static double
    // NumPy❗✔️: MyPyFloat_AsDouble(PyObject *obj)
    // NumPy❗✔️: {
    // NumPy❗✔️:     double ret = 0;
    // NumPy❗✔️:     PyObject *num;
    // NumPy❗✔️:
    // NumPy❗✔️:     if (obj == Py_None) {
    // NumPy❗✔️:         return NPY_NAN;
    // NumPy❗✔️:     }
    // NumPy❗✔️:     num = PyNumber_Float(obj);
    // NumPy❗✔️:     if (num == NULL) {
    // NumPy❗✔️:         return -1;
    // NumPy❗✔️:     }
    // NumPy❗✔️:     ret = PyFloat_AS_DOUBLE(num);
    // NumPy❗✔️:     Py_DECREF(num);
    // NumPy❗✔️:     return ret;
    // NumPy❗✔️: }
    // NumPy❗✔️:
    // NumPy❗✔️:
    // NumPy❗✔️: static float
    // NumPy❗✔️: MyPyFloat_AsFloat(PyObject *obj)
    // NumPy❗✔️: {
    // NumPy❗✔️:     double d_val = MyPyFloat_AsDouble(obj);
    // NumPy❗✔️:     if (error_converting(d_val)) {
    // NumPy❗✔️:         return -1;
    // NumPy❗✔️:     }
    // NumPy❗✔️:     float res = (float)d_val;
    // NumPy❗✔️:     if (NPY_UNLIKELY(npy_isinf(res) && !npy_isinf(d_val))) {
    // NumPy❗✔️:         if (PyUFunc_GiveFloatingpointErrors("cast", NPY_FPE_OVERFLOW) < 0) {
    // NumPy❗✔️:             return -1;
    // NumPy❗✔️:         }
    // NumPy❗✔️:     }
    // NumPy❗✔️:     return res;
    // NumPy❗✔️: }
    // NumPy 2.5.3 array_assign_array.c 153-173
    // NumPy❗✔️:         /* Process the innermost dimension */
    // NumPy❗✔️:         char *args[2] = {src_data, dst_data};
    // NumPy❗✔️:         result = cast_info.func(&cast_info.context,
    // NumPy❗✔️:                                 args, &shape_it[0], strides,
    // NumPy❗✔️:                                 cast_info.auxdata);
    // NumPy❗✔️:         if (result < 0) {
    // NumPy❗✔️:             goto fail;
    // NumPy❗✔️:         }
    // NumPy❗✔️:     } NPY_RAW_ITER_TWO_NEXT(idim, ndim, coord, shape_it,
    // NumPy❗✔️:                             dst_data, dst_strides_it,
    // NumPy❗✔️:                             src_data, src_strides_it);
    // NumPy❗✔️:
    // NumPy❗✔️:     NPY_END_THREADS;
    // NumPy❗✔️:     NPY_cast_info_xfree(&cast_info);
    // NumPy❗✔️:
    // NumPy❗✔️:     if (!(method_flags & NPY_METH_NO_FLOATINGPOINT_ERRORS)) {
    // NumPy❗✔️:         int fpes = npy_get_floatstatus_barrier((char*)&src_data);
    // NumPy❗✔️:         if (fpes && PyUFunc_GiveFloatingpointErrors("cast", fpes) < 0) {
    // NumPy❗✔️:             return -1;
    // NumPy❗✔️:         }
    // NumPy❗✔️:     }
    // NumPy 2.5.3 first parses a Python double. Report overflow at each
    // narrowing and again at the end of a successful array cast. A failed
    // element bypasses the final status check. Cast a column before assignment,
    // preserving the original column-major failure order.
    const OVERFLOW: &str = "overflow encountered in cast";
    let mut overflow = false;
    let mut cast = Vec::with_capacity(values.len());
    for s in values {
        if masked(s) {
            cast.push(f32::NAN);
            continue;
        }
        let d = numeric_text(s)
            .and_then(|v| v.parse::<f64>().ok())
            .ok_or_else(|| {
                Error::new(
                    Kind::Value,
                    format!("could not convert string to float: np.str_({})", quoted(s)),
                )
            })?;
        let value = d as f32;
        cast.push(value);
        if value.is_infinite() && !d.is_infinite() {
            warnings.push(OVERFLOW.into());
            overflow = true;
        }
    }
    if overflow {
        warnings.push(OVERFLOW.into());
    }
    Ok(cast)
}

fn coordinates(
    columns: &Columns,
    params: &CcdComponentParams,
    warnings: &mut Vec<String>,
) -> Result<Vec<[f32; 3]>, Error> {
    // Biotite convert.py 1450-1478
    // Biotite✔️✔️:     coord_fields = [f"pdbx_model_Cartn_{dim}_ideal" for dim in ("x", "y", "z")]
    // Biotite✔️✔️:     alt_coord_fields = [f"model_Cartn_{dim}" for dim in ("x", "y", "z")]
    // Biotite✔️✔️:     if not use_ideal_coord:
    // Biotite✔️✔️:         # Swap with the fallback option
    // Biotite✔️✔️:         coord_fields, alt_coord_fields = alt_coord_fields, coord_fields
    // Biotite✔️✔️:     try:
    // Biotite✔️✔️:         array.coord = _parse_component_coordinates(
    // Biotite✔️✔️:             [atom_category[field] for field in coord_fields]
    // Biotite✔️✔️:         )
    // Biotite✔️✔️:     except Exception as err:
    // Biotite✔️✔️:         if isinstance(err, KeyError):
    // Biotite✔️✔️:             key = err.args[0]
    // Biotite✔️✔️:             warnings.warn(
    // Biotite✔️✔️:                 f"Attribute '{key}' not found within 'chem_comp_atom' category. "
    // Biotite✔️✔️:                 f"The fallback coordinates will be used instead",
    // Biotite✔️✔️:                 UserWarning,
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:         elif isinstance(err, ValueError):
    // Biotite✔️✔️:             warnings.warn(
    // Biotite✔️✔️:                 "The coordinates are missing for some atoms. "
    // Biotite✔️✔️:                 "The fallback coordinates will be used instead",
    // Biotite✔️✔️:                 UserWarning,
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             raise
    // Biotite✔️✔️:         array.coord = _parse_component_coordinates(
    // Biotite✔️✔️:             [atom_category[field] for field in alt_coord_fields],
    // Biotite✔️✔️:             allow_missing=allow_missing_coord,
    // Biotite✔️✔️:         )
    let (first, alternate) = if params.use_ideal_coord {
        (IDEAL, MODEL)
    } else {
        (MODEL, IDEAL)
    };
    let err = match coordinate_array(columns, first, false, warnings) {
        Ok(coord) => return Ok(coord),
        Err(err) => err,
    };
    warnings.push(match err.kind {
        Kind::Key => format!(
            "Attribute {} not found within 'chem_comp_atom' category. The fallback coordinates will be used instead",
            err.message
        ),
        Kind::Value => "The coordinates are missing for some atoms. The fallback coordinates will be used instead".into(),
        _ => return Err(err),
    });
    coordinate_array(columns, alternate, params.allow_missing_coord, warnings)
}

fn bond_type(order: &str, aromatic: &str) -> Result<CcdComponentBondType, Error> {
    // Biotite convert.py 115-124, 1501-1501
    // Biotite✔️✔️: COMP_BOND_ORDER_TO_TYPE = {
    // Biotite✔️✔️:     ("SING", "N"): BondType.SINGLE,
    // Biotite✔️✔️:     ("DOUB", "N"): BondType.DOUBLE,
    // Biotite✔️✔️:     ("TRIP", "N"): BondType.TRIPLE,
    // Biotite✔️✔️:     ("QUAD", "N"): BondType.QUADRUPLE,
    // Biotite✔️✔️:     ("SING", "Y"): BondType.AROMATIC_SINGLE,
    // Biotite✔️✔️:     ("DOUB", "Y"): BondType.AROMATIC_DOUBLE,
    // Biotite✔️✔️:     ("TRIP", "Y"): BondType.AROMATIC_TRIPLE,
    // Biotite✔️✔️:     ("AROM", "Y"): BondType.AROMATIC,
    // Biotite✔️✔️: }
    // Biotite✔️✔️:             bond_type = COMP_BOND_ORDER_TO_TYPE[order.upper(), aromatic_flag.upper()]
    // Biotite bonds.rs 15-26
    // Biotite✔️✔️: pub enum BondType {
    // Biotite✔️✔️:     Any = 0,
    // Biotite✔️✔️:     Single = 1,
    // Biotite✔️✔️:     Double = 2,
    // Biotite✔️✔️:     Triple = 3,
    // Biotite✔️✔️:     Quadruple = 4,
    // Biotite✔️✔️:     AromaticSingle = 5,
    // Biotite✔️✔️:     AromaticDouble = 6,
    // Biotite✔️✔️:     AromaticTriple = 7,
    // Biotite✔️✔️:     Coordination = 8,
    // Biotite✔️✔️:     Aromatic = 9,
    // Biotite✔️✔️: }
    use CcdComponentBondType::*;
    let order = order.to_uppercase();
    let aromatic = aromatic.to_uppercase();
    match (order.as_str(), aromatic.as_str()) {
        ("SING", "N") => Ok(Single),
        ("DOUB", "N") => Ok(Double),
        ("TRIP", "N") => Ok(Triple),
        ("QUAD", "N") => Ok(Quadruple),
        ("SING", "Y") => Ok(AromaticSingle),
        ("DOUB", "Y") => Ok(AromaticDouble),
        ("TRIP", "Y") => Ok(AromaticTriple),
        ("AROM", "Y") => Ok(Aromatic),
        _ => Err(Error::new(
            Kind::Key,
            format!("({}, {})", quoted(&order), quoted(&aromatic)),
        )),
    }
}

fn add_bond(
    bonds: &mut Vec<CcdComponentBond>,
    i: BioAtomId,
    j: BioAtomId,
    bond_type: CcdComponentBondType,
) -> Result<(), Error> {
    // Biotite bonds.rs 933-952, 124-143, 1456-1475, 146-148
    // Biotite✔️✔️:     pub fn add_bond(
    // Biotite✔️✔️:         &mut self,
    // Biotite✔️✔️:         atom_index1: isize,
    // Biotite✔️✔️:         atom_index2: isize,
    // Biotite✔️✔️:         bond_type: BondType,
    // Biotite✔️✔️:     ) -> PyResult<()> {
    // Biotite✔️✔️:         let new_bond = Bond::new(atom_index1, atom_index2, bond_type, self.atom_count)?;
    // Biotite✔️✔️:
    // Biotite✔️✔️:         // Check if bond already exists
    // Biotite✔️✔️:         for bond in &mut self.bonds {
    // Biotite✔️✔️:             if bond.equal_atoms(&new_bond) {
    // Biotite✔️✔️:                 bond.bond_type = new_bond.bond_type;
    // Biotite✔️✔️:                 return Ok(());
    // Biotite✔️✔️:             }
    // Biotite✔️✔️:         }
    // Biotite✔️✔️:
    // Biotite✔️✔️:         // Bond doesn't exist, add it
    // Biotite✔️✔️:         self.bonds.push(new_bond);
    // Biotite✔️✔️:         Ok(())
    // Biotite✔️✔️:     }
    // Biotite✔️✔️:     pub fn new(
    // Biotite✔️✔️:         atom1: isize,
    // Biotite✔️✔️:         atom2: isize,
    // Biotite✔️✔️:         bond_type: BondType,
    // Biotite✔️✔️:         atom_count: usize,
    // Biotite✔️✔️:     ) -> PyResult<Self> {
    // Biotite✔️✔️:         let a1 = to_positive_index(atom1, atom_count)?;
    // Biotite✔️✔️:         let a2 = to_positive_index(atom2, atom_count)?;
    // Biotite✔️✔️:         if a1 == a2 {
    // Biotite✔️✔️:             return Err(exceptions::PyValueError::new_err(
    // Biotite✔️✔️:                 "An atom cannot be bonded to itself",
    // Biotite✔️✔️:             ));
    // Biotite✔️✔️:         }
    // Biotite✔️✔️:         let (a1, a2) = if a1 <= a2 { (a1, a2) } else { (a2, a1) };
    // Biotite✔️✔️:         Ok(Bond {
    // Biotite✔️✔️:             atom1: a1,
    // Biotite✔️✔️:             atom2: a2,
    // Biotite✔️✔️:             bond_type,
    // Biotite✔️✔️:         })
    // Biotite✔️✔️:     }
    // Biotite✔️✔️: fn to_positive_index(index: isize, array_length: usize) -> PyResult<usize> {
    // Biotite✔️✔️:     if index < 0 {
    // Biotite✔️✔️:         let pos_index = array_length as isize + index;
    // Biotite✔️✔️:         if pos_index < 0 {
    // Biotite✔️✔️:             return Err(exceptions::PyIndexError::new_err(format!(
    // Biotite✔️✔️:                 "Index {} is out of range for an atom count of {}",
    // Biotite✔️✔️:                 index, array_length
    // Biotite✔️✔️:             )));
    // Biotite✔️✔️:         }
    // Biotite✔️✔️:         Ok(pos_index as usize)
    // Biotite✔️✔️:     } else {
    // Biotite✔️✔️:         if index >= array_length as isize {
    // Biotite✔️✔️:             return Err(exceptions::PyIndexError::new_err(format!(
    // Biotite✔️✔️:                 "Index {} is out of range for an atom count of {}",
    // Biotite✔️✔️:                 index, array_length
    // Biotite✔️✔️:             )));
    // Biotite✔️✔️:         }
    // Biotite✔️✔️:         Ok(index as usize)
    // Biotite✔️✔️:     }
    // Biotite✔️✔️: }
    // Biotite✔️✔️:     fn equal_atoms(&self, other: &Bond) -> bool {
    // Biotite✔️✔️:         self.atom1 == other.atom1 && self.atom2 == other.atom2
    // Biotite✔️✔️:     }
    // The only indices passed by get_component come from matching selected
    // rows, so they are already nonnegative and in bounds. Keep the same
    // linear vector search and overwrite the original slot of a repeated pair.
    if i == j {
        return Err(Error::new(
            Kind::Value,
            "An atom cannot be bonded to itself",
        ));
    }
    let (atom1, atom2) = if i <= j { (i, j) } else { (j, i) };
    if let Some(previous) = bonds
        .iter_mut()
        .find(|b| b.atom1 == atom1 && b.atom2 == atom2)
    {
        previous.bond_type = bond_type;
    } else {
        bonds.push(CcdComponentBond {
            atom1,
            atom2,
            bond_type,
        });
    }
    Ok(())
}

fn bonds(
    block: &ComponentBlock<'_>,
    res_name: Option<&str>,
    atoms: &[CcdComponentAtom],
    warnings: &mut Vec<String>,
) -> Result<Option<Vec<CcdComponentBond>>, Error> {
    // Biotite convert.py 1480-1490
    // Biotite✔️✔️:     try:
    // Biotite✔️✔️:         bond_category = block["chem_comp_bond"]
    // Biotite✔️✔️:         if res_name is not None:
    // Biotite✔️✔️:             bond_category = _filter(
    // Biotite✔️✔️:                 bond_category, bond_category["comp_id"].as_array() == res_name
    // Biotite✔️✔️:             )
    // Biotite✔️✔️:     except KeyError:
    // Biotite✔️✔️:         warnings.warn(
    // Biotite✔️✔️:             "Category 'chem_comp_bond' not found. No bonds will be parsed",
    // Biotite✔️✔️:             UserWarning,
    // Biotite✔️✔️:         )
    // The KeyError handler also covers a missing comp_id during filtering.
    // Missing endpoint or order columns are outside that handler.
    let mut category = block
        .category("chem_comp_bond")
        .map_err(Error::deserialization)?;
    if let (Some(columns), Some(name)) = (&mut category, res_name)
        && let Err(error) = filter(columns, name)
    {
        if error.kind != Kind::Key {
            return Err(error);
        }
        category = None;
    }
    let Some(columns) = category else {
        warnings.push("Category 'chem_comp_bond' not found. No bonds will be parsed".into());
        return Ok(None);
    };

    // Biotite convert.py 1491-1503
    // Biotite✔️✔️:     else:
    // Biotite✔️✔️:         bonds = BondList(array.array_length())
    // Biotite✔️✔️:         for atom1, atom2, order, aromatic_flag in zip(
    // Biotite✔️✔️:             bond_category["atom_id_1"].as_array(str),
    // Biotite✔️✔️:             bond_category["atom_id_2"].as_array(str),
    // Biotite✔️✔️:             bond_category["value_order"].as_array(str),
    // Biotite✔️✔️:             bond_category["pdbx_aromatic_flag"].as_array(str),
    // Biotite✔️✔️:         ):
    // Biotite✔️✔️:             atom_i = np.where(array.atom_name == atom1)[0][0]
    // Biotite✔️✔️:             atom_j = np.where(array.atom_name == atom2)[0][0]
    // Biotite✔️✔️:             bond_type = COMP_BOND_ORDER_TO_TYPE[order.upper(), aromatic_flag.upper()]
    // Biotite✔️✔️:             bonds.add_bond(atom_i, atom_j, bond_type)
    // Biotite✔️✔️:         array.bonds = bonds
    // Biotite bonds.rs 315-321, 381-386, 659-661
    // Biotite✔️✔️:     #[pyo3(signature = (atom_count, bonds=None))]
    // Biotite✔️✔️:     pub fn new<'py>(
    // Biotite✔️✔️:         py: Python<'py>,
    // Biotite✔️✔️:         atom_count: usize,
    // Biotite✔️✔️:         bonds: Option<&Bound<'py, PyAny>>,
    // Biotite✔️✔️:     ) -> PyResult<Self> {
    // Biotite✔️✔️:         match bonds {
    // Biotite✔️✔️:             None => Ok(BondList {
    // Biotite✔️✔️:                 atom_count,
    // Biotite✔️✔️:                 bonds: Vec::new(),
    // Biotite✔️✔️:             }),
    // Biotite✔️✔️:         }
    // Biotite✔️✔️:     }
    // Biotite✔️✔️:     pub fn get_atom_count(&self) -> usize {
    // Biotite✔️✔️:         self.atom_count
    // Biotite✔️✔️:     }
    // Biotite atoms.py 381-388
    // Biotite✔️✔️:         elif attr == "bonds":
    // Biotite✔️✔️:             if isinstance(value, BondList):
    // Biotite✔️✔️:                 if value.get_atom_count() != self._array_length:
    // Biotite✔️✔️:                     raise ValueError(
    // Biotite✔️✔️:                         f"Array length is {self._array_length}, "
    // Biotite✔️✔️:                         f"but bond list has {value.get_atom_count()} atoms"
    // Biotite✔️✔️:                     )
    // Biotite✔️✔️:                 super().__setattr__("_bonds", value)
    // Position yields the exact first np.where match in each ordered scan
    // without allocating a Boolean mask. Both endpoint lookups precede order
    // validation, which in turn precedes self-bond rejection.
    let mut result = Vec::new();
    let endpoint = |name: &str| {
        let i = atoms
            .iter()
            .position(|a| a.atom_name == name)
            .ok_or_else(|| {
                Error::new(
                    Kind::Index,
                    "index 0 is out of bounds for axis 0 with size 0",
                )
            })?;
        u32::try_from(i)
            .map(BioAtomId::new)
            .map_err(|_| Error::new(Kind::Overflow, "Component row exceeds BioAtomId range"))
    };
    let first = column(&columns, "atom_id_1")?;
    let second = column(&columns, "atom_id_2")?;
    let orders = column(&columns, "value_order")?;
    let flags = column(&columns, "pdbx_aromatic_flag")?;
    for (((a, b), order), flag) in first.iter().zip(second).zip(orders).zip(flags) {
        let i = endpoint(a)?;
        let j = endpoint(b)?;
        add_bond(&mut result, i, j, bond_type(order, flag)?)?;
    }
    Ok(Some(result))
}

/// Read the selected original block, including its header, as a structural component.
pub(super) fn component_atoms(
    text: &str,
    params: &CcdComponentParams,
) -> Result<CcdComponent, CcdComponentError> {
    // Biotite convert.py 490-498, 1426-1440
    // Biotite✔️✔️: def _get_block(pdbx_component: _PDBxFile, block_name: str | None) -> _Block:
    // Biotite✔️✔️:     if not isinstance(pdbx_component, (CIFBlock, BinaryCIFBlock)):
    // Biotite✔️✔️:         # Determine block
    // Biotite✔️✔️:         if block_name is None:
    // Biotite✔️✔️:             return pdbx_component.block
    // Biotite✔️✔️:         else:
    // Biotite✔️✔️:             return pdbx_component[block_name]
    // Biotite✔️✔️:     else:
    // Biotite✔️✔️:         return pdbx_component
    // Biotite✔️✔️:     block = _get_block(pdbx_file, data_block)
    // Biotite✔️✔️:
    // Biotite✔️✔️:     try:
    // Biotite✔️✔️:         atom_category = block["chem_comp_atom"]
    // Biotite✔️✔️:     except KeyError:
    // Biotite✔️✔️:         raise InvalidFileError("Missing 'chem_comp_atom' category in file")
    // Biotite✔️✔️:     if res_name is not None:
    // Biotite✔️✔️:         atom_category = _filter(
    // Biotite✔️✔️:             atom_category, atom_category["comp_id"].as_array() == res_name
    // Biotite✔️✔️:         )
    // Biotite✔️✔️:         if atom_category.row_count == 0:
    // Biotite✔️✔️:             raise KeyError(
    // Biotite✔️✔️:                 f"No rows with residue name '{res_name}' found in "
    // Biotite✔️✔️:                 f"'chem_comp_atom' category"
    // Biotite✔️✔️:             )
    let block = ComponentBlock::new(text).map_err(Error::deserialization)?;
    let mut category = block
        .category("chem_comp_atom")
        .map_err(Error::deserialization)?
        .ok_or_else(|| {
            Error::new(
                Kind::InvalidFile,
                "Missing 'chem_comp_atom' category in file",
            )
        })?;
    if let Some(name) = &params.res_name {
        filter(&mut category, name)?;
    }
    let atoms = atoms(&mut category)?;
    let mut warnings = Vec::new();
    let converted: Result<_, Error> = (|| {
        let coordinates = coordinates(&category, params, &mut warnings)?;
        let bonds = bonds(&block, params.res_name.as_deref(), &atoms, &mut warnings)?;
        Ok((coordinates, bonds))
    })();
    // Biotite convert.py 1505-1505
    // Biotite✔️✔️:     return array
    // Preserve warnings even when a later column or bond failed.
    match converted {
        Ok((coordinates, bonds)) => Ok(CcdComponent {
            atoms,
            coordinates,
            bonds,
            warnings,
        }),
        Err(mut error) => {
            error.warnings = warnings;
            Err(error)
        }
    }
}

// CPython 3.13.12 str.isprintable() uses Unicode 15.1. Rust debug escaping
// also escapes combining marks and varies with the compiler's Unicode version.
// These are the non-ASCII transitions, generated with the pinned interpreter:
// [hex(i) for i in range(128, 0x110000) if chr(i).isprintable() != chr(i-1).isprintable()]
// U+007F is nonprinting. Each successive boundary flips that state.
fn printable(c: char) -> bool {
    if c.is_ascii() {
        return !c.is_ascii_control();
    }
    const CHANGES: &[u32] = &[
        0xa1, 0xad, 0xae, 0x378, 0x37a, 0x380, 0x384, 0x38b, 0x38c, 0x38d, 0x38e, 0x3a2, 0x3a3,
        0x530, 0x531, 0x557, 0x559, 0x58b, 0x58d, 0x590, 0x591, 0x5c8, 0x5d0, 0x5eb, 0x5ef, 0x5f5,
        0x606, 0x61c, 0x61d, 0x6dd, 0x6de, 0x70e, 0x710, 0x74b, 0x74d, 0x7b2, 0x7c0, 0x7fb, 0x7fd,
        0x82e, 0x830, 0x83f, 0x840, 0x85c, 0x85e, 0x85f, 0x860, 0x86b, 0x870, 0x88f, 0x898, 0x8e2,
        0x8e3, 0x984, 0x985, 0x98d, 0x98f, 0x991, 0x993, 0x9a9, 0x9aa, 0x9b1, 0x9b2, 0x9b3, 0x9b6,
        0x9ba, 0x9bc, 0x9c5, 0x9c7, 0x9c9, 0x9cb, 0x9cf, 0x9d7, 0x9d8, 0x9dc, 0x9de, 0x9df, 0x9e4,
        0x9e6, 0x9ff, 0xa01, 0xa04, 0xa05, 0xa0b, 0xa0f, 0xa11, 0xa13, 0xa29, 0xa2a, 0xa31, 0xa32,
        0xa34, 0xa35, 0xa37, 0xa38, 0xa3a, 0xa3c, 0xa3d, 0xa3e, 0xa43, 0xa47, 0xa49, 0xa4b, 0xa4e,
        0xa51, 0xa52, 0xa59, 0xa5d, 0xa5e, 0xa5f, 0xa66, 0xa77, 0xa81, 0xa84, 0xa85, 0xa8e, 0xa8f,
        0xa92, 0xa93, 0xaa9, 0xaaa, 0xab1, 0xab2, 0xab4, 0xab5, 0xaba, 0xabc, 0xac6, 0xac7, 0xaca,
        0xacb, 0xace, 0xad0, 0xad1, 0xae0, 0xae4, 0xae6, 0xaf2, 0xaf9, 0xb00, 0xb01, 0xb04, 0xb05,
        0xb0d, 0xb0f, 0xb11, 0xb13, 0xb29, 0xb2a, 0xb31, 0xb32, 0xb34, 0xb35, 0xb3a, 0xb3c, 0xb45,
        0xb47, 0xb49, 0xb4b, 0xb4e, 0xb55, 0xb58, 0xb5c, 0xb5e, 0xb5f, 0xb64, 0xb66, 0xb78, 0xb82,
        0xb84, 0xb85, 0xb8b, 0xb8e, 0xb91, 0xb92, 0xb96, 0xb99, 0xb9b, 0xb9c, 0xb9d, 0xb9e, 0xba0,
        0xba3, 0xba5, 0xba8, 0xbab, 0xbae, 0xbba, 0xbbe, 0xbc3, 0xbc6, 0xbc9, 0xbca, 0xbce, 0xbd0,
        0xbd1, 0xbd7, 0xbd8, 0xbe6, 0xbfb, 0xc00, 0xc0d, 0xc0e, 0xc11, 0xc12, 0xc29, 0xc2a, 0xc3a,
        0xc3c, 0xc45, 0xc46, 0xc49, 0xc4a, 0xc4e, 0xc55, 0xc57, 0xc58, 0xc5b, 0xc5d, 0xc5e, 0xc60,
        0xc64, 0xc66, 0xc70, 0xc77, 0xc8d, 0xc8e, 0xc91, 0xc92, 0xca9, 0xcaa, 0xcb4, 0xcb5, 0xcba,
        0xcbc, 0xcc5, 0xcc6, 0xcc9, 0xcca, 0xcce, 0xcd5, 0xcd7, 0xcdd, 0xcdf, 0xce0, 0xce4, 0xce6,
        0xcf0, 0xcf1, 0xcf4, 0xd00, 0xd0d, 0xd0e, 0xd11, 0xd12, 0xd45, 0xd46, 0xd49, 0xd4a, 0xd50,
        0xd54, 0xd64, 0xd66, 0xd80, 0xd81, 0xd84, 0xd85, 0xd97, 0xd9a, 0xdb2, 0xdb3, 0xdbc, 0xdbd,
        0xdbe, 0xdc0, 0xdc7, 0xdca, 0xdcb, 0xdcf, 0xdd5, 0xdd6, 0xdd7, 0xdd8, 0xde0, 0xde6, 0xdf0,
        0xdf2, 0xdf5, 0xe01, 0xe3b, 0xe3f, 0xe5c, 0xe81, 0xe83, 0xe84, 0xe85, 0xe86, 0xe8b, 0xe8c,
        0xea4, 0xea5, 0xea6, 0xea7, 0xebe, 0xec0, 0xec5, 0xec6, 0xec7, 0xec8, 0xecf, 0xed0, 0xeda,
        0xedc, 0xee0, 0xf00, 0xf48, 0xf49, 0xf6d, 0xf71, 0xf98, 0xf99, 0xfbd, 0xfbe, 0xfcd, 0xfce,
        0xfdb, 0x1000, 0x10c6, 0x10c7, 0x10c8, 0x10cd, 0x10ce, 0x10d0, 0x1249, 0x124a, 0x124e,
        0x1250, 0x1257, 0x1258, 0x1259, 0x125a, 0x125e, 0x1260, 0x1289, 0x128a, 0x128e, 0x1290,
        0x12b1, 0x12b2, 0x12b6, 0x12b8, 0x12bf, 0x12c0, 0x12c1, 0x12c2, 0x12c6, 0x12c8, 0x12d7,
        0x12d8, 0x1311, 0x1312, 0x1316, 0x1318, 0x135b, 0x135d, 0x137d, 0x1380, 0x139a, 0x13a0,
        0x13f6, 0x13f8, 0x13fe, 0x1400, 0x1680, 0x1681, 0x169d, 0x16a0, 0x16f9, 0x1700, 0x1716,
        0x171f, 0x1737, 0x1740, 0x1754, 0x1760, 0x176d, 0x176e, 0x1771, 0x1772, 0x1774, 0x1780,
        0x17de, 0x17e0, 0x17ea, 0x17f0, 0x17fa, 0x1800, 0x180e, 0x180f, 0x181a, 0x1820, 0x1879,
        0x1880, 0x18ab, 0x18b0, 0x18f6, 0x1900, 0x191f, 0x1920, 0x192c, 0x1930, 0x193c, 0x1940,
        0x1941, 0x1944, 0x196e, 0x1970, 0x1975, 0x1980, 0x19ac, 0x19b0, 0x19ca, 0x19d0, 0x19db,
        0x19de, 0x1a1c, 0x1a1e, 0x1a5f, 0x1a60, 0x1a7d, 0x1a7f, 0x1a8a, 0x1a90, 0x1a9a, 0x1aa0,
        0x1aae, 0x1ab0, 0x1acf, 0x1b00, 0x1b4d, 0x1b50, 0x1b7f, 0x1b80, 0x1bf4, 0x1bfc, 0x1c38,
        0x1c3b, 0x1c4a, 0x1c4d, 0x1c89, 0x1c90, 0x1cbb, 0x1cbd, 0x1cc8, 0x1cd0, 0x1cfb, 0x1d00,
        0x1f16, 0x1f18, 0x1f1e, 0x1f20, 0x1f46, 0x1f48, 0x1f4e, 0x1f50, 0x1f58, 0x1f59, 0x1f5a,
        0x1f5b, 0x1f5c, 0x1f5d, 0x1f5e, 0x1f5f, 0x1f7e, 0x1f80, 0x1fb5, 0x1fb6, 0x1fc5, 0x1fc6,
        0x1fd4, 0x1fd6, 0x1fdc, 0x1fdd, 0x1ff0, 0x1ff2, 0x1ff5, 0x1ff6, 0x1fff, 0x2010, 0x2028,
        0x2030, 0x205f, 0x2070, 0x2072, 0x2074, 0x208f, 0x2090, 0x209d, 0x20a0, 0x20c1, 0x20d0,
        0x20f1, 0x2100, 0x218c, 0x2190, 0x2427, 0x2440, 0x244b, 0x2460, 0x2b74, 0x2b76, 0x2b96,
        0x2b97, 0x2cf4, 0x2cf9, 0x2d26, 0x2d27, 0x2d28, 0x2d2d, 0x2d2e, 0x2d30, 0x2d68, 0x2d6f,
        0x2d71, 0x2d7f, 0x2d97, 0x2da0, 0x2da7, 0x2da8, 0x2daf, 0x2db0, 0x2db7, 0x2db8, 0x2dbf,
        0x2dc0, 0x2dc7, 0x2dc8, 0x2dcf, 0x2dd0, 0x2dd7, 0x2dd8, 0x2ddf, 0x2de0, 0x2e5e, 0x2e80,
        0x2e9a, 0x2e9b, 0x2ef4, 0x2f00, 0x2fd6, 0x2ff0, 0x3000, 0x3001, 0x3040, 0x3041, 0x3097,
        0x3099, 0x3100, 0x3105, 0x3130, 0x3131, 0x318f, 0x3190, 0x31e4, 0x31ef, 0x321f, 0x3220,
        0xa48d, 0xa490, 0xa4c7, 0xa4d0, 0xa62c, 0xa640, 0xa6f8, 0xa700, 0xa7cb, 0xa7d0, 0xa7d2,
        0xa7d3, 0xa7d4, 0xa7d5, 0xa7da, 0xa7f2, 0xa82d, 0xa830, 0xa83a, 0xa840, 0xa878, 0xa880,
        0xa8c6, 0xa8ce, 0xa8da, 0xa8e0, 0xa954, 0xa95f, 0xa97d, 0xa980, 0xa9ce, 0xa9cf, 0xa9da,
        0xa9de, 0xa9ff, 0xaa00, 0xaa37, 0xaa40, 0xaa4e, 0xaa50, 0xaa5a, 0xaa5c, 0xaac3, 0xaadb,
        0xaaf7, 0xab01, 0xab07, 0xab09, 0xab0f, 0xab11, 0xab17, 0xab20, 0xab27, 0xab28, 0xab2f,
        0xab30, 0xab6c, 0xab70, 0xabee, 0xabf0, 0xabfa, 0xac00, 0xd7a4, 0xd7b0, 0xd7c7, 0xd7cb,
        0xd7fc, 0xf900, 0xfa6e, 0xfa70, 0xfada, 0xfb00, 0xfb07, 0xfb13, 0xfb18, 0xfb1d, 0xfb37,
        0xfb38, 0xfb3d, 0xfb3e, 0xfb3f, 0xfb40, 0xfb42, 0xfb43, 0xfb45, 0xfb46, 0xfbc3, 0xfbd3,
        0xfd90, 0xfd92, 0xfdc8, 0xfdcf, 0xfdd0, 0xfdf0, 0xfe1a, 0xfe20, 0xfe53, 0xfe54, 0xfe67,
        0xfe68, 0xfe6c, 0xfe70, 0xfe75, 0xfe76, 0xfefd, 0xff01, 0xffbf, 0xffc2, 0xffc8, 0xffca,
        0xffd0, 0xffd2, 0xffd8, 0xffda, 0xffdd, 0xffe0, 0xffe7, 0xffe8, 0xffef, 0xfffc, 0xfffe,
        0x10000, 0x1000c, 0x1000d, 0x10027, 0x10028, 0x1003b, 0x1003c, 0x1003e, 0x1003f, 0x1004e,
        0x10050, 0x1005e, 0x10080, 0x100fb, 0x10100, 0x10103, 0x10107, 0x10134, 0x10137, 0x1018f,
        0x10190, 0x1019d, 0x101a0, 0x101a1, 0x101d0, 0x101fe, 0x10280, 0x1029d, 0x102a0, 0x102d1,
        0x102e0, 0x102fc, 0x10300, 0x10324, 0x1032d, 0x1034b, 0x10350, 0x1037b, 0x10380, 0x1039e,
        0x1039f, 0x103c4, 0x103c8, 0x103d6, 0x10400, 0x1049e, 0x104a0, 0x104aa, 0x104b0, 0x104d4,
        0x104d8, 0x104fc, 0x10500, 0x10528, 0x10530, 0x10564, 0x1056f, 0x1057b, 0x1057c, 0x1058b,
        0x1058c, 0x10593, 0x10594, 0x10596, 0x10597, 0x105a2, 0x105a3, 0x105b2, 0x105b3, 0x105ba,
        0x105bb, 0x105bd, 0x10600, 0x10737, 0x10740, 0x10756, 0x10760, 0x10768, 0x10780, 0x10786,
        0x10787, 0x107b1, 0x107b2, 0x107bb, 0x10800, 0x10806, 0x10808, 0x10809, 0x1080a, 0x10836,
        0x10837, 0x10839, 0x1083c, 0x1083d, 0x1083f, 0x10856, 0x10857, 0x1089f, 0x108a7, 0x108b0,
        0x108e0, 0x108f3, 0x108f4, 0x108f6, 0x108fb, 0x1091c, 0x1091f, 0x1093a, 0x1093f, 0x10940,
        0x10980, 0x109b8, 0x109bc, 0x109d0, 0x109d2, 0x10a04, 0x10a05, 0x10a07, 0x10a0c, 0x10a14,
        0x10a15, 0x10a18, 0x10a19, 0x10a36, 0x10a38, 0x10a3b, 0x10a3f, 0x10a49, 0x10a50, 0x10a59,
        0x10a60, 0x10aa0, 0x10ac0, 0x10ae7, 0x10aeb, 0x10af7, 0x10b00, 0x10b36, 0x10b39, 0x10b56,
        0x10b58, 0x10b73, 0x10b78, 0x10b92, 0x10b99, 0x10b9d, 0x10ba9, 0x10bb0, 0x10c00, 0x10c49,
        0x10c80, 0x10cb3, 0x10cc0, 0x10cf3, 0x10cfa, 0x10d28, 0x10d30, 0x10d3a, 0x10e60, 0x10e7f,
        0x10e80, 0x10eaa, 0x10eab, 0x10eae, 0x10eb0, 0x10eb2, 0x10efd, 0x10f28, 0x10f30, 0x10f5a,
        0x10f70, 0x10f8a, 0x10fb0, 0x10fcc, 0x10fe0, 0x10ff7, 0x11000, 0x1104e, 0x11052, 0x11076,
        0x1107f, 0x110bd, 0x110be, 0x110c3, 0x110d0, 0x110e9, 0x110f0, 0x110fa, 0x11100, 0x11135,
        0x11136, 0x11148, 0x11150, 0x11177, 0x11180, 0x111e0, 0x111e1, 0x111f5, 0x11200, 0x11212,
        0x11213, 0x11242, 0x11280, 0x11287, 0x11288, 0x11289, 0x1128a, 0x1128e, 0x1128f, 0x1129e,
        0x1129f, 0x112aa, 0x112b0, 0x112eb, 0x112f0, 0x112fa, 0x11300, 0x11304, 0x11305, 0x1130d,
        0x1130f, 0x11311, 0x11313, 0x11329, 0x1132a, 0x11331, 0x11332, 0x11334, 0x11335, 0x1133a,
        0x1133b, 0x11345, 0x11347, 0x11349, 0x1134b, 0x1134e, 0x11350, 0x11351, 0x11357, 0x11358,
        0x1135d, 0x11364, 0x11366, 0x1136d, 0x11370, 0x11375, 0x11400, 0x1145c, 0x1145d, 0x11462,
        0x11480, 0x114c8, 0x114d0, 0x114da, 0x11580, 0x115b6, 0x115b8, 0x115de, 0x11600, 0x11645,
        0x11650, 0x1165a, 0x11660, 0x1166d, 0x11680, 0x116ba, 0x116c0, 0x116ca, 0x11700, 0x1171b,
        0x1171d, 0x1172c, 0x11730, 0x11747, 0x11800, 0x1183c, 0x118a0, 0x118f3, 0x118ff, 0x11907,
        0x11909, 0x1190a, 0x1190c, 0x11914, 0x11915, 0x11917, 0x11918, 0x11936, 0x11937, 0x11939,
        0x1193b, 0x11947, 0x11950, 0x1195a, 0x119a0, 0x119a8, 0x119aa, 0x119d8, 0x119da, 0x119e5,
        0x11a00, 0x11a48, 0x11a50, 0x11aa3, 0x11ab0, 0x11af9, 0x11b00, 0x11b0a, 0x11c00, 0x11c09,
        0x11c0a, 0x11c37, 0x11c38, 0x11c46, 0x11c50, 0x11c6d, 0x11c70, 0x11c90, 0x11c92, 0x11ca8,
        0x11ca9, 0x11cb7, 0x11d00, 0x11d07, 0x11d08, 0x11d0a, 0x11d0b, 0x11d37, 0x11d3a, 0x11d3b,
        0x11d3c, 0x11d3e, 0x11d3f, 0x11d48, 0x11d50, 0x11d5a, 0x11d60, 0x11d66, 0x11d67, 0x11d69,
        0x11d6a, 0x11d8f, 0x11d90, 0x11d92, 0x11d93, 0x11d99, 0x11da0, 0x11daa, 0x11ee0, 0x11ef9,
        0x11f00, 0x11f11, 0x11f12, 0x11f3b, 0x11f3e, 0x11f5a, 0x11fb0, 0x11fb1, 0x11fc0, 0x11ff2,
        0x11fff, 0x1239a, 0x12400, 0x1246f, 0x12470, 0x12475, 0x12480, 0x12544, 0x12f90, 0x12ff3,
        0x13000, 0x13430, 0x13440, 0x13456, 0x14400, 0x14647, 0x16800, 0x16a39, 0x16a40, 0x16a5f,
        0x16a60, 0x16a6a, 0x16a6e, 0x16abf, 0x16ac0, 0x16aca, 0x16ad0, 0x16aee, 0x16af0, 0x16af6,
        0x16b00, 0x16b46, 0x16b50, 0x16b5a, 0x16b5b, 0x16b62, 0x16b63, 0x16b78, 0x16b7d, 0x16b90,
        0x16e40, 0x16e9b, 0x16f00, 0x16f4b, 0x16f4f, 0x16f88, 0x16f8f, 0x16fa0, 0x16fe0, 0x16fe5,
        0x16ff0, 0x16ff2, 0x17000, 0x187f8, 0x18800, 0x18cd6, 0x18d00, 0x18d09, 0x1aff0, 0x1aff4,
        0x1aff5, 0x1affc, 0x1affd, 0x1afff, 0x1b000, 0x1b123, 0x1b132, 0x1b133, 0x1b150, 0x1b153,
        0x1b155, 0x1b156, 0x1b164, 0x1b168, 0x1b170, 0x1b2fc, 0x1bc00, 0x1bc6b, 0x1bc70, 0x1bc7d,
        0x1bc80, 0x1bc89, 0x1bc90, 0x1bc9a, 0x1bc9c, 0x1bca0, 0x1cf00, 0x1cf2e, 0x1cf30, 0x1cf47,
        0x1cf50, 0x1cfc4, 0x1d000, 0x1d0f6, 0x1d100, 0x1d127, 0x1d129, 0x1d173, 0x1d17b, 0x1d1eb,
        0x1d200, 0x1d246, 0x1d2c0, 0x1d2d4, 0x1d2e0, 0x1d2f4, 0x1d300, 0x1d357, 0x1d360, 0x1d379,
        0x1d400, 0x1d455, 0x1d456, 0x1d49d, 0x1d49e, 0x1d4a0, 0x1d4a2, 0x1d4a3, 0x1d4a5, 0x1d4a7,
        0x1d4a9, 0x1d4ad, 0x1d4ae, 0x1d4ba, 0x1d4bb, 0x1d4bc, 0x1d4bd, 0x1d4c4, 0x1d4c5, 0x1d506,
        0x1d507, 0x1d50b, 0x1d50d, 0x1d515, 0x1d516, 0x1d51d, 0x1d51e, 0x1d53a, 0x1d53b, 0x1d53f,
        0x1d540, 0x1d545, 0x1d546, 0x1d547, 0x1d54a, 0x1d551, 0x1d552, 0x1d6a6, 0x1d6a8, 0x1d7cc,
        0x1d7ce, 0x1da8c, 0x1da9b, 0x1daa0, 0x1daa1, 0x1dab0, 0x1df00, 0x1df1f, 0x1df25, 0x1df2b,
        0x1e000, 0x1e007, 0x1e008, 0x1e019, 0x1e01b, 0x1e022, 0x1e023, 0x1e025, 0x1e026, 0x1e02b,
        0x1e030, 0x1e06e, 0x1e08f, 0x1e090, 0x1e100, 0x1e12d, 0x1e130, 0x1e13e, 0x1e140, 0x1e14a,
        0x1e14e, 0x1e150, 0x1e290, 0x1e2af, 0x1e2c0, 0x1e2fa, 0x1e2ff, 0x1e300, 0x1e4d0, 0x1e4fa,
        0x1e7e0, 0x1e7e7, 0x1e7e8, 0x1e7ec, 0x1e7ed, 0x1e7ef, 0x1e7f0, 0x1e7ff, 0x1e800, 0x1e8c5,
        0x1e8c7, 0x1e8d7, 0x1e900, 0x1e94c, 0x1e950, 0x1e95a, 0x1e95e, 0x1e960, 0x1ec71, 0x1ecb5,
        0x1ed01, 0x1ed3e, 0x1ee00, 0x1ee04, 0x1ee05, 0x1ee20, 0x1ee21, 0x1ee23, 0x1ee24, 0x1ee25,
        0x1ee27, 0x1ee28, 0x1ee29, 0x1ee33, 0x1ee34, 0x1ee38, 0x1ee39, 0x1ee3a, 0x1ee3b, 0x1ee3c,
        0x1ee42, 0x1ee43, 0x1ee47, 0x1ee48, 0x1ee49, 0x1ee4a, 0x1ee4b, 0x1ee4c, 0x1ee4d, 0x1ee50,
        0x1ee51, 0x1ee53, 0x1ee54, 0x1ee55, 0x1ee57, 0x1ee58, 0x1ee59, 0x1ee5a, 0x1ee5b, 0x1ee5c,
        0x1ee5d, 0x1ee5e, 0x1ee5f, 0x1ee60, 0x1ee61, 0x1ee63, 0x1ee64, 0x1ee65, 0x1ee67, 0x1ee6b,
        0x1ee6c, 0x1ee73, 0x1ee74, 0x1ee78, 0x1ee79, 0x1ee7d, 0x1ee7e, 0x1ee7f, 0x1ee80, 0x1ee8a,
        0x1ee8b, 0x1ee9c, 0x1eea1, 0x1eea4, 0x1eea5, 0x1eeaa, 0x1eeab, 0x1eebc, 0x1eef0, 0x1eef2,
        0x1f000, 0x1f02c, 0x1f030, 0x1f094, 0x1f0a0, 0x1f0af, 0x1f0b1, 0x1f0c0, 0x1f0c1, 0x1f0d0,
        0x1f0d1, 0x1f0f6, 0x1f100, 0x1f1ae, 0x1f1e6, 0x1f203, 0x1f210, 0x1f23c, 0x1f240, 0x1f249,
        0x1f250, 0x1f252, 0x1f260, 0x1f266, 0x1f300, 0x1f6d8, 0x1f6dc, 0x1f6ed, 0x1f6f0, 0x1f6fd,
        0x1f700, 0x1f777, 0x1f77b, 0x1f7da, 0x1f7e0, 0x1f7ec, 0x1f7f0, 0x1f7f1, 0x1f800, 0x1f80c,
        0x1f810, 0x1f848, 0x1f850, 0x1f85a, 0x1f860, 0x1f888, 0x1f890, 0x1f8ae, 0x1f8b0, 0x1f8b2,
        0x1f900, 0x1fa54, 0x1fa60, 0x1fa6e, 0x1fa70, 0x1fa7d, 0x1fa80, 0x1fa89, 0x1fa90, 0x1fabe,
        0x1fabf, 0x1fac6, 0x1face, 0x1fadc, 0x1fae0, 0x1fae9, 0x1faf0, 0x1faf9, 0x1fb00, 0x1fb93,
        0x1fb94, 0x1fbcb, 0x1fbf0, 0x1fbfa, 0x20000, 0x2a6e0, 0x2a700, 0x2b73a, 0x2b740, 0x2b81e,
        0x2b820, 0x2cea2, 0x2ceb0, 0x2ebe1, 0x2ebf0, 0x2ee5e, 0x2f800, 0x2fa1e, 0x30000, 0x3134b,
        0x31350, 0x323b0, 0xe0100, 0xe01f0,
    ];
    CHANGES.partition_point(|&start| start <= u32::from(c)) % 2 == 1
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ccd::CcdDocument;

    const ATOMS: &str = "data_Q\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n_chem_comp_atom.charge\n_chem_comp_atom.pdbx_model_Cartn_x_ideal\n_chem_comp_atom.pdbx_model_Cartn_y_ideal\n_chem_comp_atom.pdbx_model_Cartn_z_ideal\n_chem_comp_atom.model_Cartn_x\n_chem_comp_atom.model_Cartn_y\n_chem_comp_atom.model_Cartn_z\n";
    const BONDS: &str = "loop_\n_chem_comp_bond.comp_id\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n_chem_comp_bond.value_order\n_chem_comp_bond.pdbx_aromatic_flag\n";

    fn read(text: &str, params: &CcdComponentParams) -> Result<CcdComponent, Error> {
        let doc = CcdDocument::from_cif(text).unwrap();
        doc.component_atoms("Q", params)
    }

    #[test]
    fn ccd_fallback_replaces_whole_triple_and_preserves_warning_order() {
        let text = format!("{ATOMS}Q A D '.' 1 '?' 3 . 5 ?\nQ B X -1 2 3 4 9 8 7\n");
        let mut params = CcdComponentParams::default();
        let error = read(&text, &params).unwrap_err();
        assert_eq!(error.kind, Kind::Value);
        assert_eq!(error.warnings.len(), 1);
        params.allow_missing_coord = true;
        let result = read(&text, &params).unwrap();
        assert_eq!(result.atoms[0].charge, 0);
        assert_eq!(result.atoms[1].charge, -1);
        assert!(result.coordinates[0][0].is_nan());
        assert!(result.coordinates[0][2].is_nan());
        assert_eq!(result.coordinates[0][1], 5.);
        assert_eq!(result.coordinates[1], [9., 8., 7.]);
        assert_eq!(
            result.warnings,
            [
                "The coordinates are missing for some atoms. The fallback coordinates will be used instead",
                "Missing coordinates for some atoms. Those will be set to nan",
                "Missing coordinates for some atoms. Those will be set to nan",
                "Category 'chem_comp_bond' not found. No bonds will be parsed",
            ]
        );
        assert!(result.bonds.is_none());
        params.use_ideal_coord = false;
        let reverse = read(&text, &params).unwrap();
        assert_eq!(reverse.coordinates[1], [2., 3., 4.]);
        assert!(reverse.coordinates[0][1].is_nan());
        assert_eq!(reverse.warnings.len(), 3);
    }

    #[test]
    fn ccd_missing_axis_precedes_mask_and_malformed_numeric_fallback() {
        let text = format!("{ATOMS}Q A C ? ? 2 3 bad 5 6\n").replace("Cartn_z_ideal", "other");
        let err = read(&text, &CcdComponentParams::default()).unwrap_err();
        assert_eq!(err.kind, Kind::Value);
        assert_eq!(
            err.message,
            "could not convert string to float: np.str_('bad')"
        );
        assert_eq!(
            err.warnings,
            [
                "Attribute 'pdbx_model_Cartn_z_ideal' not found within 'chem_comp_atom' category. The fallback coordinates will be used instead"
            ]
        );
        let missing = text.replace("model_Cartn_y\n", "other_y\n");
        let err = read(
            &missing,
            &CcdComponentParams {
                allow_missing_coord: true,
                ..Default::default()
            },
        )
        .unwrap_err();
        assert_eq!(err.kind, Kind::Key);
        assert_eq!(err.message, "'model_Cartn_y'");
    }

    #[test]
    fn ccd_annotation_casts_preserve_names_and_binary32_rounding() {
        let text = format!(
            "{ATOMS}LONG_NAME LONGER_THAN_SIX Abc ' +١_٢ ' 1.0000000596046447753906251 -1e-51 1e40 4 5 6\n"
        );
        let result = read(&text, &CcdComponentParams::default()).unwrap();
        let a = &result.atoms[0];
        assert_eq!(
            (&*a.res_name, &*a.atom_name, &*a.element, a.charge),
            ("LONG_NAME", "LONGER_THAN_SIX", "Abc", 12)
        );
        assert!(a.hetero && a.chain_id.is_empty() && a.ins_code.is_empty() && a.res_id == 0);
        assert_eq!(
            result.coordinates[0].map(f32::to_bits),
            [0x3f800000, 0x80000000, 0x7f800000]
        );
        assert_eq!(
            &result.warnings[..2],
            [
                "overflow encountered in cast",
                "overflow encountered in cast"
            ]
        );
        assert_eq!(
            charge("9223372036854775808").unwrap_err().kind,
            Kind::Overflow
        );
        assert_eq!(charge("2.0").unwrap_err().kind, Kind::Value);
        assert_eq!(
            charge("\u{200b}").unwrap_err().message,
            r"invalid literal for int() with base 10: np.str_('\u200b')"
        );
        assert_eq!(
            quoted("\u{ad}\u{e0200}\u{301}"),
            "'\\xad\\U000e0200\u{301}'"
        );
    }

    #[test]
    fn ccd_filter_keeps_first_endpoint_and_last_bond_type_in_first_slot() {
        let text = format!(
            "{ATOMS}Q A C 0 1 2 3 4 5 6\nq X X bad ? ? ? ? ? ?\nQ B H 0 0 0 0 1 2 3\nQ A O 0 2 2 2 4 5 6\nQ C N 0 1 2 3 4 5 6\n{BONDS}Q B A SING N\nq X Y invalid N\nQ C B arom y\nQ A B dOuB Y\n"
        );
        let mut params = CcdComponentParams {
            res_name: Some("Q".into()),
            ..Default::default()
        };
        let result = read(&text, &params).unwrap();
        assert_eq!(result.atoms.len(), 4);
        let triples = result
            .bonds
            .unwrap()
            .into_iter()
            .map(|b| (b.atom1.value(), b.atom2.value(), b.bond_type as u8))
            .collect::<Vec<_>>();
        assert_eq!(triples, [(0, 1, 6), (1, 3, 9)]);
        let no_selection = text
            .replace("Q B A", "q B A")
            .replace("Q C B", "q C B")
            .replace("Q A B", "q A B");
        let err = read(&no_selection, &params).unwrap_err();
        assert_eq!(err.kind, Kind::Value);
        assert_eq!(err.message, "Array must contain at least one element");
        let no_comp_id = text.replace("_chem_comp_bond.comp_id", "_chem_comp_bond.other");
        assert!(read(&no_comp_id, &params).unwrap().bonds.is_none());
        params.res_name = Some("Z".into());
        assert_eq!(read(&text, &params).unwrap_err().message, err.message);
    }

    #[test]
    fn ccd_bond_failure_order_and_ragged_annotation_length() {
        let params = CcdComponentParams::default();
        for (bond, kind, msg) in [
            (
                "Q A B AROM N",
                Kind::Index,
                "index 0 is out of bounds for axis 0 with size 0",
            ),
            ("Q A A AROM N", Kind::Key, "('AROM', 'N')"),
            (
                "Q A A SING N",
                Kind::Value,
                "An atom cannot be bonded to itself",
            ),
        ] {
            let text = format!("{ATOMS}Q A C 0 1 2 3 4 5 6\n{BONDS}{bond}\n");
            let error = read(&text, &params).unwrap_err();
            assert_eq!((error.kind, error.message.as_str()), (kind, msg));
        }
        let text = "data_Q\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.atom_id.foo\nQ C O\n";
        assert_eq!(
            read(text, &params).unwrap_err().message,
            "Expected array length 1, but got 2"
        );
    }
}
