![PyPI - Version](https://img.shields.io/pypi/v/fastapy?label=version&color=blue)
![tests workflow](https://github.com/aziele/fastapy/actions/workflows/run-tests.yml/badge.svg)
![OS](https://img.shields.io/badge/OS-Linux%20MacOS%20Windows-7373e3)
[![Python versions](https://img.shields.io/pypi/pyversions/fastapy)](https://pypi.org/project/fastapy/)
[![License](https://img.shields.io/github/license/aziele/fastapy)](https://github.com/aziele/fastapy/blob/main/LICENSE)

# fastapy

A lightweight Python package to read and write sequences in [FASTA format](https://en.wikipedia.org/wiki/FASTA_format).

- No dependencies beyond the Python standard library.
- Reads plain and compressed files (`.gz`, `.bz2`, `.zip`).
- Writes plain and compressed files (`.gz`, `.bz2`).
- Reads one record at a time, so you can process large FASTA files without loading all records into memory.

## Installation

Requires Python 3.10 or later. Install from [PyPI](https://pypi.org/project/fastapy/):

```bash
pip install fastapy
```

Or install directly from GitHub:

```bash
pip install "git+https://github.com/aziele/fastapy.git"
```

## Quick start

```python
import fastapy

for record in fastapy.parse("sequences.fasta"):
    print(record.id, record.desc, len(record))
```

Running this code on the [example file](#example-file) prints:

```text
P01308 Insulin [Homo sapiens] 110
P01501 Melittin [Apis mellifera] 70
ENO94161.1 RRM domain-containing RNA-binding protein 79
```

Each FASTA entry consists of a header line beginning with `>` and the sequence that follows it. fastapy represents each entry as a `Record` object. The first whitespace-delimited field in the header becomes `record.id`, and the remaining text becomes `record.desc`. The sequence is stored as a single string even if it spans multiple lines in the file.

| Expression | Value for the insulin record |
| --- | --- |
| `record.id` | `P01308` |
| `record.desc` | `Insulin [Homo sapiens]` (an empty string if the header has no description) |
| `record.description` | `P01308 Insulin [Homo sapiens]` |
| `record.header` | `>P01308 Insulin [Homo sapiens]` |
| `record.seq` | `MALWMRLLPLLALLALWGPD...` |
| `len(record)` | `110` |

## Example file

To run the file-based examples, save these three protein sequences as `sequences.fasta`.

```text
>P01308 Insulin [Homo sapiens]
MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAED
LQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN
>P01501 Melittin [Apis mellifera]
MKFLVNVALVFMVVYISYIYAAPEPEPAPEPEAEADAEADPEAGIGAVLKVLTTGLPALISWIKRKRQQG
>ENO94161.1 RRM domain-containing RNA-binding protein
MKLLISGLGPDTDLDTLRERMRHFGPVLDILVVREGDPERPWFIIDMDITPDVATEVARRIDGIYFHGSF
VHARVMLHD
```

## Reading sequences

### Compressed files

fastapy detects compression from the file extension (`.gz`, `.bz2`, or `.zip`). For a ZIP archive, it reads the first file in the archive.

```python
for record in fastapy.parse("sequences.fasta.gz"):
    print(record.id)
```

### File paths

Functions that accept a file path take either a string or a `pathlib.Path` object.

```python
from pathlib import Path

path = Path("data") / "sequences.fasta"
for record in fastapy.parse(path):
    print(record.id)
```

### Read the first record

`read()` returns the first record in a FASTA file.

```python
record = fastapy.read("sequences.fasta")
print(record.description)
```

```text
P01308 Insulin [Homo sapiens]
```

### Load all records into a list

`parse()` returns an iterator. To keep all records in memory for indexing or repeated iteration, convert it to a list.

```python
records = list(fastapy.parse("sequences.fasta"))
print(len(records))
print(records[0].id)
print(records[-1].id)
```

```text
3
P01308
ENO94161.1
```

### Look up records by id

`to_dict()` creates a dictionary keyed by record id. If two records share an id, it raises `ValueError`.

```python
records = fastapy.to_dict(fastapy.parse("sequences.fasta"))
print(list(records))
print(records["P01501"].seq)
```

```text
['P01308', 'P01501', 'ENO94161.1']
MKFLVNVALVFMVVYISYIYAAPEPEPAPEPEAEADAEADPEAGIGAVLKVLTTGLPALISWIKRKRQQG
```

### Read from an open file

Use `parse_handle()` to read records from an open file.

```python
with open("sequences.fasta") as handle:
    for record in fastapy.parse_handle(handle):
        print(record.id)
```

### Empty sequences and invalid files

A header without a sequence gives a record with an empty `seq`. Blank lines are ignored. Any other text before the first header raises `ValueError`. Files are read and written as UTF-8.

## Writing sequences

### Write records to a file

`write()` accepts a single record or an iterable of records and returns the number of records written. It uses gzip or bzip2 compression for paths ending in `.gz` or `.bz2`, respectively.

```python
records = fastapy.parse("sequences.fasta")
count = fastapy.write(records, "copy.fasta.gz")
print(count)
```

```text
3
```

An existing output file is replaced only after all records have been written. If an error occurs, the original file is kept. This also makes it safe to write to the file you are reading from, for example to change its line width:

```python
fastapy.write(fastapy.parse("copy.fasta.gz"), "copy.fasta.gz", wrap=60)
```

`write()` consumes the iterator returned by `parse()`. To write the same records again, call `parse()` again or load them into a list before the first write.

`write()` also accepts an open file and leaves it open for the caller to close.

```python
with open("copy.fasta", "w") as handle:
    fastapy.write(fastapy.parse("sequences.fasta"), handle)
```

### Format individual records

`record.format()` returns a record as FASTA text. This example writes only sequences that are at least 75 amino acids long.

```python
with open("long_sequences.fasta", "w") as handle:
    for record in fastapy.parse("sequences.fasta"):
        if len(record) >= 75:
            handle.write(record.format())
```

The file `long_sequences.fasta` contains:

```text
>P01308 Insulin [Homo sapiens]
MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPL
ALEGSLQKRGIVEQCCTSICSLYQLENYCN
>ENO94161.1 RRM domain-containing RNA-binding protein
MKLLISGLGPDTDLDTLRERMRHFGPVLDILVVREGDPERPWFIIDMDITPDVATEVARRIDGIYFHGSFVHARVMLHD
```

### Set the sequence line width

`record.format()` and `write()` wrap sequence lines at 80 characters by default. Set `wrap` to a different width, or use `wrap=0` or `wrap=None` to put each sequence on a single line.

```python
record = fastapy.read("sequences.fasta")
print(record.format(wrap=40), end="")
```

```text
>P01308 Insulin [Homo sapiens]
MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALY
LVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPL
ALEGSLQKRGIVEQCCTSICSLYQLENYCN
```

To write unwrapped sequences to a file, pass `wrap=0` to `write()`.

```python
records = fastapy.parse("sequences.fasta")
fastapy.write(records, "copy.fasta", wrap=0)
```

## Creating records

```python
record = fastapy.Record(
    id="melittin",
    seq="GIGAVLKVLTTGLPALISWIKRKRQQ",
    desc="mature peptide",
)
print(record.format(), end="")
print(len(record))
print("KRKR" in record)
```

```text
>melittin mature peptide
GIGAVLKVLTTGLPALISWIKRKRQQ
26
True
```

## Coming from Biopython

fastapy follows the naming of Biopython's `SeqIO`, so switching takes only small changes. `record.id` and `record.description` mean the same in both packages.

### Same task, side by side

| Task | Biopython | fastapy |
| --- | --- | --- |
| Import | `from Bio import SeqIO` | `import fastapy` |
| Iterate over records | `SeqIO.parse("a.fasta", "fasta")` | `fastapy.parse("a.fasta")` |
| Read a `.gz` file | `SeqIO.parse(gzip.open("a.fasta.gz", "rt"), "fasta")` | `fastapy.parse("a.fasta.gz")` |
| Get the first record | `next(SeqIO.parse("a.fasta", "fasta"))` | `fastapy.read("a.fasta")` |
| Index records by id | `SeqIO.to_dict(records)` | `fastapy.to_dict(records)` |
| Write records | `SeqIO.write(records, "b.fasta", "fasta")` | `fastapy.write(records, "b.fasta")` |
| Format a record | `record.format("fasta")` | `record.format()` |

### What is different

| | Biopython `SeqIO` | fastapy |
| --- | --- | --- |
| Dependencies | NumPy | None |
| Import time* | about 190 ms | about 20 ms |
| Compressed files | Opened by the user | Detected from the file extension |
| Error while writing a file | Leaves a partly written file | Keeps the original file |
| Writing to the file being read | Can lose records | Safe |
| Sequence line width | 60 | 80 by default, set with `wrap` |
| `record.seq` | `Seq` object | Plain string |
| File with several records | `SeqIO.read()` raises an error | `fastapy.read()` returns the first record |
| Sequence methods (e.g. `translate()`) | Yes | No |
| Other formats (e.g. GenBank, FASTQ) | Yes | No |

<sub>* Median of 30 runs with Biopython 1.89 and Python 3.13 on Linux, excluding Python's own startup time.</sub>

## Changelog

See [CHANGELOG.md](CHANGELOG.md) for the changes in each release.

## Testing

From the repository root:

```bash
pip install pytest
pytest
```

## License

Distributed under the terms of the [MIT License](https://github.com/aziele/fastapy/blob/main/LICENSE).