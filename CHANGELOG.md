# Changelog

All notable changes to fastapy are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project uses [Semantic Versioning](https://semver.org/).

## [1.3.1] - 2026-12-19

### Changed

- The license is now MIT (previously GPL-3.0-or-later).

### Documentation

- Added a "Coming from Biopython" section to the README.

## [1.3.0] - 2026-12-19

### Added

- `Record.header` property: the header line including the leading `>` (e.g. `>NP_002433.1 RNA-binding protein`). `Record.description` is the same line without the `>`.

### Changed

- Python 3.10 or later is now required. Python 3.8 and 3.9 are no longer supported.
- Parsing now raises `ValueError` if there is text before the first header. Previously this text was returned as a record with `id=None`.
- Files are now always read as UTF-8, matching `write()`. Previously the system default encoding was used, which could corrupt non-ASCII descriptions on Windows.
- `write()` now checks `wrap` before writing, even if there are no records.
- The `to_dict()` error for repeated ids now says `Duplicated id` instead of `Duplicated key`.

### Fixed

- `write()` no longer destroys an existing file when an error occurs or when the records are being parsed from that same file. The file is now replaced only after all records have been written.
- Records with an empty sequence are no longer skipped when parsing.
- Blank lines before the first header no longer produce a record with `id=None`.
- Files starting with a UTF-8 byte order mark (BOM) are now read correctly.

### Testing

- Continuous integration now runs on Python 3.10–3.14.

## [1.2.0] - 2026-12-11

### Changed

- `Record.description` no longer includes the leading `>`. It now returns the identifier and description joined by a space (e.g. `NP_002433.1 RNA-binding protein`). `Record.format()` and `write()` add the `>` when writing.
- The default sequence line width for `Record.format()` and `write()` is now 80 characters (previously 70).
- `Record.format()` now checks the `wrap` argument in the same way as `write()`: a non-integer `wrap` raises `TypeError` and a negative one raises `ValueError`. Previously a negative `wrap` in `format()` silently produced records without sequences.
- `Record.desc` defaults to an empty string instead of `None`, so records created in code behave the same as records read from a file. Passing `desc=None` also gives an empty string.

### Fixed

- Corrected docstring examples for `Record.__iter__`, `Record.format()` and `to_dict()`, which did not match the actual output.

### Documentation

- Rewrote the README with a quick start, a small example file, and the output of every example.
- Added this changelog.

## [1.1.0] - 2026-09-24

### Added

- `write()` function to save one record or an iterable of records to a file path, `pathlib.Path` or open text handle. Output can be gzip- or bzip2-compressed based on the file extension. Returns the number of records written.
- `DEFAULT_WRAP` constant for the default sequence line width.

### Changed

- Parsing now removes all whitespace inside sequence lines (spaces, tabs and `\r`), not only at line ends.

### Documentation

- Updated the README for the new `write()` function.

## [1.0.6] - 2026-09-24

### Changed

- Compression is now detected from the file extension (`.gz`, `.gzip`, `.bz2`, `.zip`, case-insensitive) instead of the first bytes of the file. Files with any other extension are read as plain text, and `parse()` no longer raises `ValueError` for an unknown compression type.
- Package metadata uses an SPDX license expression (`GPL-3.0-or-later`) and requires `setuptools>=77`.

### Testing

- Migrated the test suite from `unittest` to pytest.
- Continuous integration now also runs on Python 3.13 and 3.14.

## [1.0.5] - 2024-11-17

### Fixed

- `read()` on a plain-text FASTA file no longer prints a spurious "Exception ignored … unknown compression type" error.

### Testing

- Added tests for `read()` on gzip, bzip2 and ZIP files.

## [1.0.4] - 2024-09-30

### Changed

- Switched the build backend from flit to setuptools.

### Testing

- Moved tests to the `tests/` directory and added a GitHub Actions workflow running the tests on Python 3.8–3.12.

### Documentation

- Added version, test-status and platform badges to the README.

## [1.0.3] - 2023-03-19

First release on PyPI.

- `Record` class with `id`, `seq`, `desc`, `description`, `format()`, `len()`, `in` and iteration.
- `parse()` and `parse_handle()` to iterate over FASTA records.
- `read()` to get the first record of a file.
- `to_dict()` to index records by identifier.
- Reading of gzip, bzip2 and ZIP compressed files.
