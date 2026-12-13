//! CCD metadata adapted from PDBe CCDUtils 2.0.1,
//! 3c7e7e694c1fbaf59d9d4ad77d67aacb70e57597, Apache-2.0.
//! Copyright 2018 EMBL - European Bioinformatics Institute.
//! Calendar validation and integer conversion follow CPython 3.13.12,
//! 1cbe481834751b0125e006042ffbd8cd5eaec8a8 (PSF license). The Rust
//! reader validates the three fields directly and stores a detached date.
//! Gemmi 0.7.5 scalar and table primitives live in crate::cif.

use super::{
    CcdMoleculeError as Error, molecule::value, numeric::numeric_text, structural::quoted,
};
use crate::cif::{CifBlock, CifValue, cif_as_f64};
pub use cosmolkit_bio::{CcdDate, CcdDescriptor, CcdProperties, CcdReleaseStatus};
use std::borrow::Cow;

/// Read the original block after graph construction and optional sanitization.
/// Identifier records follow the entire descriptor sequence.
#[doc(hidden)]
pub fn ccd_metadata(block: &CifBlock) -> Result<(CcdProperties, Vec<CcdDescriptor>), Error> {
    // CCDUtils core/ccd_reader.py 179-185
    // CCDUtils✔️✔️:     descriptors = _parse_pdb_descriptors(
    // CCDUtils✔️✔️:         cif_block, "_pdbx_chem_comp_descriptor.", "descriptor"
    // CCDUtils✔️✔️:     )
    // CCDUtils✔️✔️:     descriptors += _parse_pdb_descriptors(
    // CCDUtils✔️✔️:         cif_block, "_pdbx_chem_comp_identifier.", "identifier"
    // CCDUtils✔️✔️:     )
    // CCDUtils✔️✔️:     properties = _parse_pdb_properties(cif_block)
    // Category names are immutable. Keep exact membership checks independent
    // of Gemmi's case-insensitive tag lookup. Append both projections to one
    // vector in O(rows + decoded bytes) after the fixed table lookups.
    let categories = block.mmcif_category_names();
    let mut records = Vec::new();
    for (category, label) in [
        ("_pdbx_chem_comp_descriptor.", "descriptor"),
        ("_pdbx_chem_comp_identifier.", "identifier"),
    ] {
        if categories.iter().any(|key| key == category) {
            append_records(block, category, label, &mut records)?;
        }
    }
    // The D1 category check normally guarantees this precondition. Keep a
    // direct call on an unvalidated block distinct from a missing scalar.
    if !categories.iter().any(|key| key == "_chem_comp.") {
        return Err(Error::MissingCategories("_chem_comp.".into()));
    }
    Ok((properties(block)?, records))
}

fn append_records(
    block: &CifBlock,
    category: &str,
    label: &str,
    records: &mut Vec<CcdDescriptor>,
) -> Result<(), Error> {
    // CCDUtils core/ccd_reader.py 373,386-403
    // CCDUtils✔️✔️: def _parse_pdb_descriptors(cif_block, cat_name, label="descriptor"):
    // CCDUtils✔️✔️:     descriptors = []
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     if cat_name not in cif_block.get_mmcif_category_names():
    // CCDUtils✔️✔️:         return descriptors
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     descriptors_block = cif_block.find(
    // CCDUtils✔️✔️:         cat_name, [label, "type", "program", "program_version"]
    // CCDUtils✔️✔️:     )
    // CCDUtils✔️✔️:     for row in descriptors_block:
    // CCDUtils✔️✔️:         d = Descriptor(
    // CCDUtils✔️✔️:             type=cif.as_string(row[f"{cat_name}type"]),
    // CCDUtils✔️✔️:             program=cif.as_string(row[f"{cat_name}program"]),
    // CCDUtils✔️✔️:             program_version=cif.as_string(row[f"{cat_name}program_version"]),
    // CCDUtils✔️✔️:             value=cif.as_string(row[f"{cat_name}{label}"]),
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:         descriptors.append(d)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     return descriptors
    // CCDUtils core/models.py 167,179-182
    // CCDUtils✔️✔️: class Descriptor(NamedTuple):
    // CCDUtils✔️✔️:     type: str
    // CCDUtils✔️✔️:     program: str
    // CCDUtils✔️✔️:     program_version: str
    // CCDUtils✔️✔️:     value: str
    // The caller already checked the category. One missing required column
    // makes this whole projection empty, even if other columns have values.
    let table = block.find(category, &[label, "type", "program", "program_version"])?;
    records.reserve(table.len());
    for row in table.iter() {
        records.push(CcdDescriptor {
            descriptor_type: value(&row, 1)?.decoded(),
            program: value(&row, 2)?.decoded(),
            program_version: value(&row, 3)?.decoded(),
            value: value(&row, 0)?.decoded(),
        });
    }
    Ok(())
}

fn properties(block: &CifBlock) -> Result<CcdProperties, Error> {
    // CCDUtils core/ccd_reader.py 406,415-438
    // CCDUtils✔️✔️: def _parse_pdb_properties(cif_block):
    // CCDUtils✔️✔️:     properties = None
    // CCDUtils✔️✔️:     if "_chem_comp." in cif_block.get_mmcif_category_names():
    // CCDUtils✔️✔️:         mod_date = cif_block.find_value("_chem_comp.pdbx_modified_date")
    // CCDUtils✔️✔️:         if cif.is_null(mod_date):
    // CCDUtils✔️✔️:             d = date(1970, 1, 1)
    // CCDUtils✔️✔️:         else:
    // CCDUtils✔️✔️:             mod_date = mod_date.split("-")
    // CCDUtils✔️✔️:             d = date(int(mod_date[0]), int(mod_date[1]), int(mod_date[2]))
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         rel_status = ReleaseStatus.from_str(
    // CCDUtils✔️✔️:             cif_block.find_value("_chem_comp.pdbx_release_status")
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:         formula_weight = cif_block.find_value("_chem_comp.formula_weight")
    // CCDUtils✔️✔️:         weight = 0.0 if cif.is_null(formula_weight) else cif.as_number(formula_weight)
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         properties = CCDProperties(
    // CCDUtils✔️✔️:             id=cif.as_string(cif_block.find_value("_chem_comp.id")),
    // CCDUtils✔️✔️:             name=cif.as_string(cif_block.find_value("_chem_comp.name")),
    // CCDUtils✔️✔️:             formula=cif.as_string(cif_block.find_value("_chem_comp.formula")),
    // CCDUtils✔️✔️:             modified_date=d,
    // CCDUtils✔️✔️:             pdbx_release_status=rel_status,
    // CCDUtils✔️✔️:             weight=weight,
    // CCDUtils✔️✔️:         )
    // CCDUtils✔️✔️:     return properties
    // CCDUtils core/models.py 232-233,246-251
    // CCDUtils✔️✔️: @dataclass
    // CCDUtils✔️✔️: class CCDProperties:
    // CCDUtils✔️✔️:     id: str
    // CCDUtils✔️✔️:     name: str
    // CCDUtils✔️✔️:     formula: str
    // CCDUtils✔️✔️:     modified_date: date
    // CCDUtils✔️✔️:     pdbx_release_status: ReleaseStatus
    // CCDUtils✔️✔️:     weight: float
    // Gemmi cifdoc.hpp 841-853
    // Gemmi✔️✔️: inline const std::string* Block::find_value(const std::string& tag) const {
    // Gemmi✔️✔️:   std::string lctag = gemmi::to_lower(tag);
    // Gemmi✔️✔️:   for (const Item& i : items)
    // Gemmi✔️✔️:     if (i.type == ItemType::Pair && gemmi::iequal(i.pair[0], lctag))
    // Gemmi✔️✔️:       return &i.pair[1];
    // Gemmi✔️✔️:   for (const Item& i : items)
    // Gemmi✔️✔️:     if (i.type == ItemType::Loop) {
    // Gemmi✔️✔️:       int pos = i.loop.find_tag_lc(lctag);
    // Gemmi✔️✔️:       if (pos != -1 && i.loop.tags.size() == i.loop.values.size())
    // Gemmi✔️✔️:         return &i.loop.values[pos];
    // Gemmi✔️✔️:     }
    // Gemmi✔️✔️:   return nullptr;
    // Gemmi✔️✔️: }
    // Gemmi python/read.cpp 43-47,53
    // Gemmi✔️✔️:   cif.def("as_string", (std::string (*)(const std::string&)) &cif::as_string,
    // Gemmi✔️✔️:           nb::arg("value"), "Get string content (no quotes) from raw string.");
    // Gemmi✔️✔️:   cif.def("as_number", &cif::as_number,
    // Gemmi✔️✔️:           nb::arg("value"), nb::arg("default")=NAN,
    // Gemmi✔️✔️:           "Returns float number from string");
    // Gemmi✔️✔️:   cif.def("is_null", &cif::is_null, nb::arg("value"));
    // A missing scalar becomes None at the Python boundary. Gemmi's
    // string-only bindings reject that before inspecting a null marker.
    // Preserve the source evaluation order across six borrowed lookups.
    let nullable = |tag: &'static str| {
        block
            .find_value(tag)
            .ok_or(Error::MissingNullableProperty { tag })
    };
    let string = |tag: &'static str| {
        block
            .find_value(tag)
            .map(CifValue::decoded)
            .ok_or(Error::MissingStringProperty { tag })
    };
    let modified_date = date(nullable("_chem_comp.pdbx_modified_date")?)?;
    let status = block
        .find_value("_chem_comp.pdbx_release_status")
        .ok_or(Error::MissingReleaseStatus)?;
    let pdbx_release_status = release_status(status.raw());
    let weight = nullable("_chem_comp.formula_weight")?;
    let weight = if weight.is_null() {
        0.0
    } else {
        cif_as_f64(weight.raw(), f64::NAN)?
    };
    Ok(CcdProperties {
        id: string("_chem_comp.id")?,
        name: string("_chem_comp.name")?,
        formula: string("_chem_comp.formula")?,
        modified_date,
        pdbx_release_status,
        weight,
    })
}

fn release_status(raw: &str) -> CcdReleaseStatus {
    // CCDUtils core/models.py 79,89-98,108-121
    // CCDUtils✔️✔️: class ReleaseStatus(IntEnum):
    // CCDUtils✔️✔️:     NOT_SET = 0
    // CCDUtils✔️✔️:     DEL = 1
    // CCDUtils✔️✔️:     HOLD = 2
    // CCDUtils✔️✔️:     HPUB = 3
    // CCDUtils✔️✔️:     OBS = 4
    // CCDUtils✔️✔️:     REF_ONLY = 5
    // CCDUtils✔️✔️:     REL = 6
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:     @staticmethod
    // CCDUtils✔️✔️:     def from_str(s):
    // CCDUtils✔️✔️:         if s.upper() == "DEL":
    // CCDUtils✔️✔️:             return ReleaseStatus.DEL
    // CCDUtils✔️✔️:         if s.upper() == "HOLD":
    // CCDUtils✔️✔️:             return ReleaseStatus.HOLD
    // CCDUtils✔️✔️:         if s.upper() == "HPUB":
    // CCDUtils✔️✔️:             return ReleaseStatus.HPUB
    // CCDUtils✔️✔️:         if s.upper() == "OBS":
    // CCDUtils✔️✔️:             return ReleaseStatus.OBS
    // CCDUtils✔️✔️:         if s.upper() == "REF_ONLY":
    // CCDUtils✔️✔️:             return ReleaseStatus.REF_ONLY
    // CCDUtils✔️✔️:         if s.upper() == "REL":
    // CCDUtils✔️✔️:             return ReleaseStatus.REL
    // CCDUtils✔️✔️:
    // CCDUtils✔️✔️:         return ReleaseStatus.NOT_SET
    // Uppercase the raw token once. Quotes remain significant.
    match raw.to_uppercase().as_str() {
        "DEL" => CcdReleaseStatus::Del,
        "HOLD" => CcdReleaseStatus::Hold,
        "HPUB" => CcdReleaseStatus::Hpub,
        "OBS" => CcdReleaseStatus::Obs,
        "REF_ONLY" => CcdReleaseStatus::RefOnly,
        "REL" => CcdReleaseStatus::Rel,
        _ => CcdReleaseStatus::NotSet,
    }
}

fn date_integer(part: Option<&str>) -> Result<Cow<'_, str>, Error> {
    // CPython Objects/longobject.c 28,2953-2962,3113-3140
    // CPython❗✔️: #define _MAX_STR_DIGITS_ERROR_FMT_TO_INT "Exceeds the limit (%d digits) for integer string conversion: value has %zd digits; use sys.set_int_max_str_digits() to increase the limit"
    // CPython❗✔️:         if (digits > _PY_LONG_MAX_STR_DIGITS_THRESHOLD) {
    // CPython❗✔️:             PyInterpreterState *interp = _PyInterpreterState_GET();
    // CPython❗✔️:             int max_str_digits = interp->long_state.max_str_digits;
    // CPython❗✔️:             if ((max_str_digits > 0) && (digits > max_str_digits)) {
    // CPython❗✔️:                 PyErr_Format(PyExc_ValueError, _MAX_STR_DIGITS_ERROR_FMT_TO_INT,
    // CPython❗✔️:                              max_str_digits, digits);
    // CPython❗✔️:                 *res = NULL;
    // CPython❗✔️:                 return 0;
    // CPython❗✔️:             }
    // CPython❗✔️:         }
    // CPython❗✔️: PyObject *
    // CPython❗✔️: PyLong_FromUnicodeObject(PyObject *u, int base)
    // CPython❗✔️: {
    // CPython❗✔️:     PyObject *result, *asciidig;
    // CPython❗✔️:     const char *buffer;
    // CPython❗✔️:     char *end = NULL;
    // CPython❗✔️:     Py_ssize_t buflen;
    // CPython❗✔️:
    // CPython❗✔️:     asciidig = _PyUnicode_TransformDecimalAndSpaceToASCII(u);
    // CPython❗✔️:     if (asciidig == NULL)
    // CPython❗✔️:         return NULL;
    // CPython❗✔️:     assert(PyUnicode_IS_ASCII(asciidig));
    // CPython❗✔️:     /* Simply get a pointer to existing ASCII characters. */
    // CPython❗✔️:     buffer = PyUnicode_AsUTF8AndSize(asciidig, &buflen);
    // CPython❗✔️:     assert(buffer != NULL);
    // CPython❗✔️:
    // CPython❗✔️:     result = PyLong_FromString(buffer, &end, base);
    // CPython❗✔️:     if (end == NULL || (result != NULL && end == buffer + buflen)) {
    // CPython❗✔️:         Py_DECREF(asciidig);
    // CPython❗✔️:         return result;
    // CPython❗✔️:     }
    // CPython❗✔️:     Py_DECREF(asciidig);
    // CPython❗✔️:     Py_XDECREF(result);
    // CPython❗✔️:     PyErr_Format(PyExc_ValueError,
    // CPython❗✔️:                  "invalid literal for int() with base %d: %.200R",
    // CPython❗✔️:                  base, u);
    // CPython❗✔️:     return NULL;
    // CPython❗✔️: }
    // Python evaluates each index and int() call before fetching the next
    // field. A minus sign is itself a separator. A leading plus is valid.
    // Retaining the validated digits defers fixed-width errors until date().
    let raw = part.ok_or(Error::IncompleteModifiedDate)?;
    if let Some(number) = numeric_text(raw) {
        let digits = number.strip_prefix('+').unwrap_or(&number);
        if !digits.is_empty() && digits.bytes().all(|c| c.is_ascii_digit()) {
            if digits.len() > 4300 {
                return Err(Error::InvalidModifiedDate(format!(
                    "Exceeds the limit (4300 digits) for integer string conversion: value has {} digits; use sys.set_int_max_str_digits() to increase the limit",
                    digits.len()
                )));
            }
            return Ok(number);
        }
    }
    let literal: String = quoted(raw).chars().take(200).collect();
    Err(Error::InvalidModifiedDate(format!(
        "invalid literal for int() with base 10: {literal}"
    )))
}

fn date_argument(number: &str) -> Result<i32, Error> {
    // CPython Python/getargs.c 677-695
    // CPython✔️✔️:     case 'i': {/* signed int */
    // CPython✔️✔️:         int *p = va_arg(*p_va, int *);
    // CPython✔️✔️:         long ival = PyLong_AsLong(arg);
    // CPython✔️✔️:         if (ival == -1 && PyErr_Occurred())
    // CPython✔️✔️:             RETURN_ERR_OCCURRED;
    // CPython✔️✔️:         else if (ival > INT_MAX) {
    // CPython✔️✔️:             PyErr_SetString(PyExc_OverflowError,
    // CPython✔️✔️:                             "signed integer is greater than maximum");
    // CPython✔️✔️:             RETURN_ERR_OCCURRED;
    // CPython✔️✔️:         }
    // CPython✔️✔️:         else if (ival < INT_MIN) {
    // CPython✔️✔️:             PyErr_SetString(PyExc_OverflowError,
    // CPython✔️✔️:                             "signed integer is less than minimum");
    // CPython✔️✔️:             RETURN_ERR_OCCURRED;
    // CPython✔️✔️:         }
    // CPython✔️✔️:         else
    // CPython✔️✔️:             *p = ival;
    // CPython✔️✔️:         break;
    // CPython✔️✔️:     }
    // The pinned LP64 interpreter converts through a signed 64-bit long.
    // Validated fields are nonnegative and cannot reach the negative limit.
    let long = number
        .parse::<i64>()
        .map_err(|_| Error::ModifiedDateOverflow("Python int too large to convert to C long"))?;
    i32::try_from(long)
        .map_err(|_| Error::ModifiedDateOverflow("signed integer is greater than maximum"))
}

fn date(token: &CifValue) -> Result<CcdDate, Error> {
    // CCDUtils core/ccd_reader.py 417-422
    // CCDUtils✔️✔️:         mod_date = cif_block.find_value("_chem_comp.pdbx_modified_date")
    // CCDUtils✔️✔️:         if cif.is_null(mod_date):
    // CCDUtils✔️✔️:             d = date(1970, 1, 1)
    // CCDUtils✔️✔️:         else:
    // CCDUtils✔️✔️:             mod_date = mod_date.split("-")
    // CCDUtils✔️✔️:             d = date(int(mod_date[0]), int(mod_date[1]), int(mod_date[2]))
    // CPython Modules/_datetimemodule.c 3152-3157,1129-1142,247-248,637-656,393-396,404-426
    // CPython✔️✔️:     if (PyArg_ParseTupleAndKeywords(args, kw, "iii", date_kws,
    // CPython✔️✔️:                                     &year, &month, &day)) {
    // CPython✔️✔️:         self = new_date_ex(year, month, day, type);
    // CPython✔️✔️:     }
    // CPython✔️✔️:     return self;
    // CPython✔️✔️: }
    // CPython✔️✔️: static PyObject *
    // CPython✔️✔️: new_date_ex(int year, int month, int day, PyTypeObject *type)
    // CPython✔️✔️: {
    // CPython✔️✔️:     PyDateTime_Date *self;
    // CPython✔️✔️:
    // CPython✔️✔️:     if (check_date_args(year, month, day) < 0) {
    // CPython✔️✔️:         return NULL;
    // CPython✔️✔️:     }
    // CPython✔️✔️:
    // CPython✔️✔️:     self = (PyDateTime_Date *)(type->tp_alloc(type, 0));
    // CPython✔️✔️:     if (self != NULL)
    // CPython✔️✔️:         set_date_fields(self, year, month, day);
    // CPython✔️✔️:     return (PyObject *)self;
    // CPython✔️✔️: }
    // CPython✔️✔️: #define MINYEAR 1
    // CPython✔️✔️: #define MAXYEAR 9999
    // CPython✔️✔️: static int
    // CPython✔️✔️: check_date_args(int year, int month, int day)
    // CPython✔️✔️: {
    // CPython✔️✔️:
    // CPython✔️✔️:     if (year < MINYEAR || year > MAXYEAR) {
    // CPython✔️✔️:         PyErr_Format(PyExc_ValueError, "year %i is out of range", year);
    // CPython✔️✔️:         return -1;
    // CPython✔️✔️:     }
    // CPython✔️✔️:     if (month < 1 || month > 12) {
    // CPython✔️✔️:         PyErr_SetString(PyExc_ValueError,
    // CPython✔️✔️:                         "month must be in 1..12");
    // CPython✔️✔️:         return -1;
    // CPython✔️✔️:     }
    // CPython✔️✔️:     if (day < 1 || day > days_in_month(year, month)) {
    // CPython✔️✔️:         PyErr_SetString(PyExc_ValueError,
    // CPython✔️✔️:                         "day is out of range for month");
    // CPython✔️✔️:         return -1;
    // CPython✔️✔️:     }
    // CPython✔️✔️:     return 0;
    // CPython✔️✔️: }
    // CPython✔️✔️: static const int _days_in_month[] = {
    // CPython✔️✔️:     0, /* unused; this vector uses 1-based indexing */
    // CPython✔️✔️:     31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31
    // CPython✔️✔️: };
    // CPython✔️✔️: static int
    // CPython✔️✔️: is_leap(int year)
    // CPython✔️✔️: {
    // CPython✔️✔️:     /* Cast year to unsigned.  The result is the same either way, but
    // CPython✔️✔️:      * C can generate faster code for unsigned mod than for signed
    // CPython✔️✔️:      * mod (especially for % 4 -- a good compiler should just grab
    // CPython✔️✔️:      * the last 2 bits when the LHS is unsigned).
    // CPython✔️✔️:      */
    // CPython✔️✔️:     const unsigned int ayear = (unsigned int)year;
    // CPython✔️✔️:     return ayear % 4 == 0 && (ayear % 100 != 0 || ayear % 400 == 0);
    // CPython✔️✔️: }
    // CPython✔️✔️:
    // CPython✔️✔️: /* year, month -> number of days in that month in that year */
    // CPython✔️✔️: static int
    // CPython✔️✔️: days_in_month(int year, int month)
    // CPython✔️✔️: {
    // CPython✔️✔️:     assert(month >= 1);
    // CPython✔️✔️:     assert(month <= 12);
    // CPython✔️✔️:     if (month == 2 && is_leap(year))
    // CPython✔️✔️:         return 29;
    // CPython✔️✔️:     else
    // CPython✔️✔️:         return _days_in_month[month];
    // CPython✔️✔️: }
    if token.is_null() {
        return Ok(CcdDate {
            year: 1970,
            month: 1,
            day: 1,
        });
    }
    // Exactly three components are used. Validate spellings left to right,
    // then perform the three argument conversions before calendar checks.
    // Borrow the tokens so ignored suffixes need no copies.
    let mut fields = token.raw().split('-');
    let year = date_integer(fields.next())?;
    let month = date_integer(fields.next())?;
    let day = date_integer(fields.next())?;
    let year = date_argument(&year)?;
    let month = date_argument(&month)?;
    let day = date_argument(&day)?;
    if !(1..=9999).contains(&year) {
        return Err(Error::InvalidModifiedDate(format!(
            "year {year} is out of range"
        )));
    }
    if !(1..=12).contains(&month) {
        return Err(Error::InvalidModifiedDate("month must be in 1..12".into()));
    }
    const DAYS: [i32; 12] = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
    let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
    let limit = if month == 2 && leap {
        29
    } else {
        DAYS[month as usize - 1]
    };
    if !(1..=limit).contains(&day) {
        return Err(Error::InvalidModifiedDate(
            "day is out of range for month".into(),
        ));
    }
    Ok(CcdDate {
        year: year as u16,
        month: month as u8,
        day: day as u8,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ccd::CcdDocument;

    const SCALARS: &str = "data_Mixed
_chem_comp.id FX
_chem_comp.name 'Sample name'
_chem_comp.formula ?
_chem_comp.pdbx_modified_date 2000-02-29
_chem_comp.pdbx_release_status rEl
_chem_comp.formula_weight -0(123)
";

    fn read(text: &str) -> Result<(CcdProperties, Vec<CcdDescriptor>), Error> {
        let document = CcdDocument::from_cif(text)?;
        ccd_metadata(document.block(0).unwrap())
    }

    #[test]
    fn ccd_metadata_keeps_descriptor_then_identifier_order_and_null_literals() {
        let records = "loop_
_pdbx_chem_comp_identifier.type
_pdbx_chem_comp_identifier.identifier
_pdbx_chem_comp_identifier.program_version
_pdbx_chem_comp_identifier.program
NAME 'B name' 2 XYZ
NAME 'A name' 2 XYZ
loop_
_pdbx_chem_comp_descriptor.program
_pdbx_chem_comp_descriptor.type
_pdbx_chem_comp_descriptor.program_version
_pdbx_chem_comp_descriptor.descriptor
ABC SMILES . 'C C'
ABC OTHER '?' ?
";
        let (props, rows) = read(&format!("{SCALARS}{records}")).unwrap();
        assert_eq!(props.id, "FX");
        assert_eq!(props.name, "Sample name");
        assert_eq!(props.formula, "");
        assert_eq!(props.modified_date.to_string(), "2000-02-29");
        assert_eq!(props.pdbx_release_status, CcdReleaseStatus::Rel);
        assert_eq!(props.weight.to_bits(), (-0.0_f64).to_bits());
        let values = rows
            .iter()
            .map(|row| {
                (
                    row.descriptor_type.as_str(),
                    row.program.as_str(),
                    row.program_version.as_str(),
                    row.value.as_str(),
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(
            values,
            [
                ("SMILES", "ABC", "", "C C"),
                ("OTHER", "ABC", "?", ""),
                ("NAME", "XYZ", "2", "B name"),
                ("NAME", "XYZ", "2", "A name"),
            ]
        );
        let incomplete = records.replace("_descriptor.program_version", "_descriptor.extra");
        let (_, identifiers) = read(&format!("{SCALARS}{incomplete}")).unwrap();
        assert_eq!(identifiers, rows[2..]);
    }

    #[test]
    fn ccd_metadata_defaults_use_raw_nulls_and_gemmi_numbers() {
        let text = SCALARS.replace("2000-02-29", "?").replace("rEl", "'REL'");
        let (props, rows) = read(&text.replace("-0(123)", ".")).unwrap();
        assert!(rows.is_empty());
        assert_eq!(props.modified_date.to_string(), "1970-01-01");
        assert_eq!(props.pdbx_release_status, CcdReleaseStatus::NotSet);
        assert_eq!(props.weight.to_bits(), 0.0_f64.to_bits());
        let weight = |raw: &str| read(&text.replace("-0(123)", raw)).unwrap().0.weight;
        assert_eq!(weight("+12.3(4)").to_bits(), 12.3_f64.to_bits());
        assert_eq!(weight("0.125e2(34)").to_bits(), 12.5_f64.to_bits());
        for token in ["'2.5'", "'?'", "++1", "2(42)e+2", "1e-999", "1e309"] {
            assert!(weight(token).is_nan(), "{token}");
        }
        for code in ["DEL", "HOLD", "HPUB", "OBS", "REF_ONLY", "REL"] {
            assert_eq!(release_status(&code.to_lowercase()).to_string(), code);
        }
    }

    #[test]
    fn ccd_modified_date_preserves_python_conversion_and_calendar_order() {
        let parse =
            |raw: &str| read(&SCALARS.replace("2000-02-29", raw)).map(|(p, _)| p.modified_date);
        assert_eq!(
            parse("+2_000-+2-+29-extra").unwrap().to_string(),
            "2000-02-29"
        );
        for (raw, expected) in [
            ("1900-02-29", "day is out of range for month"),
            ("0-13-0", "year 0 is out of range"),
            ("2000-13-0", "month must be in 1..12"),
            ("2000-12", "list index out of range"),
            (
                "2147483648-z",
                "invalid literal for int() with base 10: 'z'",
            ),
            ("2147483648-1-1", "signed integer is greater than maximum"),
            (
                "9223372036854775808-1-1",
                "Python int too large to convert to C long",
            ),
            (
                "'2000-01-02'",
                "invalid literal for int() with base 10: \"'2000\"",
            ),
        ] {
            assert_eq!(parse(raw).unwrap_err().to_string(), expected, "{raw}");
        }
    }

    #[test]
    fn ccd_missing_properties_fail_in_reader_order() {
        let text = "data_Q\n_chem_comp.formula .\n";
        assert!(matches!(
            read(text),
            Err(Error::MissingNullableProperty {
                tag: "_chem_comp.pdbx_modified_date"
            })
        ));
        let text = format!("{text}_chem_comp.pdbx_modified_date ?\n");
        assert!(matches!(read(&text), Err(Error::MissingReleaseStatus)));
        let text = format!("{text}_chem_comp.pdbx_release_status REF_ONLY\n");
        assert!(matches!(
            read(&text),
            Err(Error::MissingNullableProperty {
                tag: "_chem_comp.formula_weight"
            })
        ));
        let text = format!("{text}_chem_comp.formula_weight ?\n");
        assert!(matches!(
            read(&text),
            Err(Error::MissingStringProperty {
                tag: "_chem_comp.id"
            })
        ));
    }
}
