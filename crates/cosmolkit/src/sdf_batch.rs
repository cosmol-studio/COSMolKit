//! Checked live-value projection of the detached batch owner.
use crate::{BatchError, BatchErrorMode, BatchRecord, BatchValidationError, MoleculeBatch};
use crate::{Molecule, SdfDataset, SdfReadParams, SdfReader, SdfRecord, SdfRecordStream};
use std::fs::File;
use std::io::{BufRead, BufReader};

fn params(params: &SdfReadParams) -> cosmolkit_batch::BatchReadParams {
    cosmolkit_batch::BatchReadParams {
        data: crate::sdf_supplier::data_params(params),
        post: cosmolkit_io::MolPostParams {
            sanitize: params.sanitize,
            remove_hs: params.remove_hs,
            expand_attachment_points: params.expand_attachment_points,
        },
    }
}
impl MoleculeBatch {
    fn from_detached(
        records: Vec<Result<cosmolkit_batch::BatchRecord, BatchError>>,
        errors: BatchErrorMode,
    ) -> Result<Self, BatchValidationError> {
        let records = records
            .into_iter()
            .enumerate()
            .map(|(index, record)| match record {
                Ok(record) => match Molecule::from_parsed_parts_with_derived_state(
                    record.topology,
                    record.coordinates,
                    record.properties,
                    record.post_state.valence,
                    record.post_state.rings,
                ) {
                    Ok(molecule) => BatchRecord::Molecule(molecule),
                    Err(e) => BatchRecord::Error(BatchError::with_source(index, "read_sdf", e)),
                },
                Err(e) => BatchRecord::Error(e),
            })
            .collect();
        Self::from_records(records, errors)
    }
    pub fn from_sdf_records(text: &str) -> Result<Self, BatchValidationError> {
        Self::from_sdf_records_with_params(
            text,
            &SdfReadParams::default(),
            BatchErrorMode::Strict,
            None,
            false,
        )
    }
    pub fn from_sdf_records_with_params(
        text: &str,
        read: &SdfReadParams,
        errors: BatchErrorMode,
        n_jobs: Option<usize>,
        progress_bar: bool,
    ) -> Result<Self, BatchValidationError> {
        Self::from_detached(
            cosmolkit_batch::read_sdf_text(text, params(read), n_jobs, progress_bar)?,
            errors,
        )
    }
    pub fn read_sdf(path: impl AsRef<std::path::Path>) -> Result<Self, BatchValidationError> {
        Self::read_sdf_with_params(
            path,
            &SdfReadParams::default(),
            BatchErrorMode::Strict,
            None,
            false,
        )
    }
    pub fn read_sdf_with_params(
        path: impl AsRef<std::path::Path>,
        read: &SdfReadParams,
        errors: BatchErrorMode,
        n_jobs: Option<usize>,
        progress_bar: bool,
    ) -> Result<Self, BatchValidationError> {
        if n_jobs == Some(0) {
            return Err(BatchValidationError::parameter(
                "n_jobs",
                "n_jobs must be >= 1",
            ));
        }
        let records = if progress_bar {
            let dataset = SdfDataset::open_with_params(path, read).map_err(|e| {
                BatchValidationError::from_record_errors(vec![BatchError::with_source(
                    0, "read_sdf", e,
                )])
            })?;
            cosmolkit_batch::read_sdf_dataset(
                dataset.detached_dataset(),
                params(read),
                n_jobs,
                true,
            )?
        } else {
            let file = crate::molecular_io::open_file(path.as_ref()).map_err(|e| {
                BatchValidationError::from_record_errors(vec![BatchError::with_source(
                    0, "read_sdf", e,
                )])
            })?;
            cosmolkit_batch::read_sdf_reader(BufReader::new(file), params(read))
        };
        Self::from_detached(records, errors)
    }
    pub fn from_dataset_indices(
        dataset: &SdfDataset,
        indices: &[usize],
        errors: BatchErrorMode,
    ) -> Result<Self, BatchValidationError> {
        let records = indices
            .iter()
            .map(|&index| batch_record(dataset.record(index), index))
            .collect();
        Self::from_records(records, errors)
    }
}
fn batch_record(record: Result<SdfRecord, crate::SdfError>, index: usize) -> BatchRecord {
    match record.and_then(|record| record.molecule().cloned()) {
        Ok(molecule) => BatchRecord::Molecule(molecule),
        Err(error) => BatchRecord::Error(BatchError::with_source(index, "read_sdf", error)),
    }
}
pub struct SdfBatchIterator {
    dataset: SdfDataset,
    position: usize,
    size: usize,
    mode: BatchErrorMode,
    n_jobs: Option<usize>,
    progress: Option<cosmolkit_batch::BatchProgressBar>,
}
fn validate_batch_params(size: usize, n_jobs: Option<usize>) -> Result<(), BatchValidationError> {
    if size == 0 {
        return Err(BatchValidationError::parameter("size", "size must be >= 1"));
    }
    if n_jobs == Some(0) {
        return Err(BatchValidationError::parameter(
            "n_jobs",
            "n_jobs must be >= 1",
        ));
    }
    Ok(())
}
impl SdfDataset {
    pub fn batches(
        &self,
        size: usize,
        errors: BatchErrorMode,
        n_jobs: Option<usize>,
        progress_bar: bool,
    ) -> Result<SdfBatchIterator, BatchValidationError> {
        validate_batch_params(size, n_jobs)?;
        Ok(SdfBatchIterator {
            dataset: self.clone(),
            position: 0,
            size,
            mode: errors,
            n_jobs,
            progress: progress_bar
                .then(|| cosmolkit_batch::BatchProgressBar::new(self.len(), "read_sdf_batches")),
        })
    }
}
impl Iterator for SdfBatchIterator {
    type Item = Result<MoleculeBatch, BatchValidationError>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.position >= self.dataset.len() {
            if let Some(progress) = self.progress.take() {
                progress.finish();
            }
            return None;
        }
        let start = self.position;
        let end = self.dataset.len().min(start.saturating_add(self.size));
        self.position = end;
        let records = (start..end)
            .map(|index| {
                let record = batch_record(self.dataset.record(index), index);
                if let Some(progress) = &self.progress {
                    progress.inc(1);
                }
                record
            })
            .collect();
        Some(
            MoleculeBatch::from_records(records, self.mode)
                .and_then(|b| b.with_parallel_jobs(self.n_jobs)),
        )
    }
}
impl std::iter::FusedIterator for SdfBatchIterator {}
pub struct SdfReaderBatchIterator<R> {
    reader: SdfRecordStream<R>,
    size: usize,
    mode: BatchErrorMode,
    n_jobs: Option<usize>,
}
impl<R: BufRead> SdfRecordStream<R> {
    /// Check batch arguments without consuming or advancing a stream.
    pub fn validate_batch_params(
        size: usize,
        n_jobs: Option<usize>,
    ) -> Result<(), BatchValidationError> {
        validate_batch_params(size, n_jobs)
    }

    pub fn batches(
        self,
        size: usize,
        errors: BatchErrorMode,
        n_jobs: Option<usize>,
    ) -> Result<SdfReaderBatchIterator<R>, BatchValidationError> {
        Self::validate_batch_params(size, n_jobs)?;
        Ok(SdfReaderBatchIterator {
            reader: self,
            size,
            mode: errors,
            n_jobs,
        })
    }
}
impl<R: BufRead> Iterator for SdfReaderBatchIterator<R> {
    type Item = Result<MoleculeBatch, BatchValidationError>;
    fn next(&mut self) -> Option<Self::Item> {
        let mut records = Vec::with_capacity(self.size);
        for _ in 0..self.size {
            let index = self.reader.records_consumed();
            match self.reader.next_record() {
                Ok(Some(record)) => records.push(batch_record(Ok(record), index)),
                Ok(None) => break,
                Err(e) => records.push(batch_record(Err(e), index)),
            }
        }
        if records.is_empty() {
            None
        } else {
            Some(
                MoleculeBatch::from_records(records, self.mode)
                    .and_then(|b| b.with_parallel_jobs(self.n_jobs)),
            )
        }
    }
}

impl SdfBatchIterator {
    pub fn next_batch(&mut self) -> Result<Option<MoleculeBatch>, BatchValidationError> {
        self.next().transpose()
    }
}
impl<R: BufRead> SdfReaderBatchIterator<R> {
    pub fn next_batch(&mut self) -> Result<Option<MoleculeBatch>, BatchValidationError> {
        self.next().transpose()
    }
}

pub use cosmolkit_batch::{BatchExportParams, BatchExportReport};
impl MoleculeBatch {
    fn export_records(&self) -> Vec<cosmolkit_batch::SdfExportRecord<'_>> {
        self.records
            .iter()
            .map(|r| match r {
                BatchRecord::Molecule(m) => {
                    cosmolkit_batch::SdfExportRecord::Molecule(m.mol_write_input())
                }
                BatchRecord::Error(e) => cosmolkit_batch::SdfExportRecord::Error(e),
            })
            .collect()
    }
    pub fn write_sdf(
        &self,
        path: impl AsRef<std::path::Path>,
    ) -> Result<BatchExportReport, BatchValidationError> {
        self.write_sdf_with_params(path, &BatchExportParams::default(), None)
    }
    pub fn write_sdf_with_params(
        &self,
        path: impl AsRef<std::path::Path>,
        params: &BatchExportParams,
        report_path: Option<&std::path::Path>,
    ) -> Result<BatchExportReport, BatchValidationError> {
        let path = crate::molecular_io::expanded_path(path.as_ref()).map_err(|e| {
            BatchValidationError::from_record_errors(vec![BatchError::with_source(
                0,
                "batch.write_sdf",
                e,
            )])
        })?;
        let params = BatchExportParams {
            errors: Some(params.errors.unwrap_or(self.error_mode)),
            n_jobs: params.n_jobs.or(self.n_jobs),
            progress_bar: params.progress_bar.or(self.progress_bar),
            ..*params
        };
        let report = cosmolkit_batch::export_sdf(&self.export_records(), &path, &params)?;
        Self::write_report(&report, report_path)?;
        Ok(report)
    }
    pub fn write_sdf_files(
        &self,
        directory: impl AsRef<std::path::Path>,
    ) -> Result<BatchExportReport, BatchValidationError> {
        self.write_sdf_files_with_params(directory, &BatchExportParams::default(), None, None)
    }
    pub fn write_sdf_files_with_params(
        &self,
        directory: impl AsRef<std::path::Path>,
        params: &BatchExportParams,
        filenames: Option<&[Option<std::path::PathBuf>]>,
        report_path: Option<&std::path::Path>,
    ) -> Result<BatchExportReport, BatchValidationError> {
        let directory = crate::molecular_io::expanded_path(directory.as_ref()).map_err(|e| {
            BatchValidationError::from_record_errors(vec![BatchError::with_source(
                0,
                "batch.write_sdf_files",
                e,
            )])
        })?;
        let params = BatchExportParams {
            errors: Some(params.errors.unwrap_or(self.error_mode)),
            n_jobs: params.n_jobs.or(self.n_jobs),
            progress_bar: params.progress_bar.or(self.progress_bar),
            ..*params
        };
        let report = cosmolkit_batch::export_sdf_files(
            &self.export_records(),
            &directory,
            &params,
            filenames,
        )?;
        Self::write_report(&report, report_path)?;
        Ok(report)
    }
    fn write_report(
        report: &BatchExportReport,
        path: Option<&std::path::Path>,
    ) -> Result<(), BatchValidationError> {
        if let Some(path) = path {
            let path = crate::molecular_io::expanded_path(path.as_ref()).map_err(|e| {
                BatchValidationError::from_record_errors(vec![BatchError::with_source(
                    0,
                    "write error report",
                    e,
                )])
            })?;
            cosmolkit_batch::write_export_report(&path, report)?;
        }
        Ok(())
    }
}

impl SdfReader {
    #[cfg(feature = "cap-batch")]
    pub fn batches(
        &self,
        size: usize,
        errors: crate::BatchErrorMode,
        n_jobs: Option<usize>,
    ) -> Result<crate::SdfReaderBatchIterator<BufReader<File>>, crate::BatchValidationError> {
        // COSMolKit❗✔️:     pub fn batches(
        // COSMolKit❗✔️:         &self,
        // COSMolKit❗✔️:         size: usize,
        // COSMolKit❗✔️:         mode: crate::BatchErrorMode,
        // COSMolKit❗✔️:         n_jobs: Option<usize>,
        // COSMolKit❗✔️:     ) -> Result<crate::SdfReaderBatchIterator<BufReader<File>>, crate::BatchValidationError> {
        // COSMolKit❗✔️:         if size == 0 {
        // COSMolKit❗✔️:             return Err(crate::BatchValidationError::parameter(
        // COSMolKit❗✔️:                 "size",
        // COSMolKit❗✔️:                 "size must be >= 1",
        // COSMolKit❗✔️:             ));
        // COSMolKit❗✔️:         }
        // COSMolKit❗✔️:         if n_jobs == Some(0) {
        // COSMolKit❗✔️:             return Err(crate::BatchValidationError::parameter(
        // COSMolKit❗✔️:                 "n_jobs",
        // COSMolKit❗✔️:                 "n_jobs must be >= 1",
        // COSMolKit❗✔️:             ));
        // COSMolKit❗✔️:         }
        // COSMolKit❗✔️:         let file = File::open(&self.path).map_err(|source| {
        // COSMolKit❗✔️:             crate::BatchValidationError::from_record_errors(vec![crate::BatchError::with_source(
        // COSMolKit❗✔️:                 0,
        // COSMolKit❗✔️:                 "SdfReader.open",
        // COSMolKit❗✔️:                 crate::MolecularIoError::Io {
        // COSMolKit❗✔️:                     path: self.path.clone(),
        // COSMolKit❗✔️:                     source,
        // COSMolKit❗✔️:                 },
        // COSMolKit❗✔️:             )])
        // COSMolKit❗✔️:         })?;
        // COSMolKit❗✔️:         SdfRecordStream::with_params(BufReader::new(file), self.params).batches(size, mode, n_jobs)
        // COSMolKit❗✔️:     }

        validate_batch_params(size, n_jobs)?;
        let file = File::open(self.path()).map_err(|source| {
            crate::BatchValidationError::from_record_errors(vec![crate::BatchError::with_source(
                0,
                "SdfReader.open",
                crate::MolecularIoError::Io {
                    path: self.path().to_path_buf(),
                    source,
                },
            )])
        })?;
        SdfRecordStream::with_params(BufReader::new(file), *self.params())
            .batches(size, errors, n_jobs)
    }
}
