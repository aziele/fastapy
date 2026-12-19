"""A lightweight Python module to read and write FASTA sequence records."""

import bz2
import gzip
import io
import os
import pathlib
import shutil
import tempfile
import zipfile
from collections.abc import Iterable, Iterator

__version__ = "1.3.0"

DEFAULT_WRAP = 80

COMPRESSION_EXTENSIONS = {
    ".gz": "gz",
    ".gzip": "gz",
    ".bz2": "bz2",
    ".zip": "zip",
}


class Record:
    """Object representing a FASTA (aka Pearson) record.

    Attributes:
        id (str): Record id (first word of the header line)
        seq (str): Sequence
        desc (str): Description (text after the id), empty if none
        description (str): Header line without '>' (id and desc)
        header (str): Header line with '>'
    """

    def __init__(self, id: str, seq: str, desc: str = ""):
        """Creates a Record.

        Example:
        >>> record = Record(id="NP_055309.2",
        ...                 seq="MRELEAKAT",
        ...                 desc="TNRC6A")
        >>> print(record)
        >NP_055309.2 TNRC6A
        MRELEAKAT
        """
        self.id = id
        self.seq = seq
        self.desc = desc if desc is not None else ""

    @property
    def description(self) -> str:
        """Returns the header line without '>' (id and desc).

        Example:
        >>> record = Record(id="NP_055309.2", seq="MRELEAKAT", desc="TNRC6A")
        >>> print(record.description)
        NP_055309.2 TNRC6A

        >>> record = Record(id="seqid", seq="ATCGA")
        >>> print(record.description)
        seqid
        """
        return f"{self.id} {self.desc}" if self.desc else self.id

    @property
    def header(self) -> str:
        """Returns the header line with '>', as written in a FASTA file.

        Example:
        >>> record = Record(id="NP_055309.2", seq="MRELEAKAT", desc="TNRC6A")
        >>> print(record.header)
        >NP_055309.2 TNRC6A
        """
        return f">{self.description}"

    def __iter__(self) -> Iterator[str]:
        """Iterates over the characters in the sequence.

        Example:
        >>> record = Record(id="seq1", seq="MREL")
        >>> for amino_acid in record:
        ...     print(amino_acid)
        M
        R
        E
        L
        """
        return iter(self.seq)

    def __contains__(self, char: str) -> bool:
        """Implements the 'in' keyword to search the sequence.

        Example:
        >>> record = Record(id="NP_055309.2", seq="MRELEAKAT", desc="TNRC6A")
        >>> print("M" in record)
        True
        """
        return char in self.seq

    def __str__(self) -> str:
        """Returns the record as a string in the FASTA format.

        Example:
        >>> record = Record(id="NP_055309.2", seq="MRELEAKAT", desc="TNRC6A")
        >>> print(record)
        >NP_055309.2 TNRC6A
        MRELEAKAT
        """
        return self.format().rstrip()

    def __len__(self) -> int:
        """Returns the length of the sequence.

        Example:
        >>> record = Record(id="NP_055309.2", seq="MRELEAKAT")
        >>> len(record)
        9
        """
        return len(self.seq)

    def format(self, wrap: int | None = DEFAULT_WRAP) -> str:
        """Returns a formatted FASTA record.

        Args:
            wrap: line length, default 80; use zero or None for no wrapping.

        Returns:
            The record as a string ending with a newline.

        Raises:
            TypeError: If `wrap` is not an integer or None.
            ValueError: If `wrap` is negative.

        Example:
        >>> record = Record(id="NP_055309.2", seq="MRELEAKAT", desc="TNRC6A")

        >>> print(record.format(), end="")
        >NP_055309.2 TNRC6A
        MRELEAKAT

        >>> print(record.format(wrap=3), end="")
        >NP_055309.2 TNRC6A
        MRE
        LEA
        KAT
        """
        _check_wrap(wrap)
        lst = [self.header, "\n"]
        if wrap:
            for i in range(0, len(self.seq), wrap):
                lst.append(f"{self.seq[i:i + wrap]}\n")
        else:
            lst.append(self.seq)
            lst.append("\n")
        return "".join(lst)


def _check_wrap(wrap: int | None) -> None:
    """Raises an exception if `wrap` is not a non-negative integer or None."""
    if wrap is None:
        return
    if isinstance(wrap, bool) or not isinstance(wrap, int):
        raise TypeError("wrap must be an integer or None")
    if wrap < 0:
        raise ValueError("wrap must be non-negative")


def parse_handle(handle: Iterable[str]) -> Iterator[Record]:
    """Iterates over `Record` objects from a FASTA file handle.

    Args:
        handle: an open text file (or another iterable of lines) containing
            FASTA sequences.

    Returns:
        A generator that yields `Record` objects.

    Raises:
        ValueError: If there is text before the first header line.

    Example:
        with open("sequences.fasta") as handle:
            for record in parse_handle(handle):
                print(record.id, record.seq, record.description)
    """
    seqid = None
    desc = ""
    seq = []
    for line in handle:
        if line.startswith(">"):
            if seqid is not None:
                yield Record(seqid, "".join(seq), desc)
                seq.clear()
            seqid = line.split()[0][1:]
            desc = line[len(seqid) + 1:].strip()
        elif seqid is not None:
            seq.append("".join(line.split()))
        elif line.strip():
            raise ValueError("Invalid FASTA: text before the first '>' header")
    if seqid is not None:
        yield Record(seqid, "".join(seq), desc)


def parse(filename: str | pathlib.Path) -> Iterator[Record]:
    """Iterates over `Record` objects from a plain or compressed FASTA file.

    The compression type is determined from the file extension.

    Args:
        filename: a name or pathlib.Path of a file containing FASTA sequences.

    Returns:
        A generator that yields `Record` objects.

    Raises:
        FileNotFoundError: If the input file cannot be found.
        OSError: If an operating system error occurs while opening the file.
        ValueError: If there is text before the first header line.
    """
    compression_type = get_compression_type(filename)
    if compression_type == "bz2":
        with bz2.open(filename, "rt", encoding="utf-8-sig") as handle:
            yield from parse_handle(handle)
    elif compression_type == "gz":
        with gzip.open(filename, "rt", encoding="utf-8-sig") as handle:
            yield from parse_handle(handle)
    elif compression_type == "zip":
        with zipfile.ZipFile(filename) as z:
            # Assuming the first file in the archive is the one we want
            inner_filename = z.namelist()[0]
            with io.TextIOWrapper(
                z.open(inner_filename), encoding="utf-8-sig"
            ) as handle:
                yield from parse_handle(handle)
    else:
        with open(filename, "rt", encoding="utf-8-sig") as handle:
            yield from parse_handle(handle)


def read(filename: str | pathlib.Path) -> Record:
    """Reads the first `Record` object from a FASTA file.

    Args:
        filename: a name or pathlib.Path of a file containing FASTA sequences.

    Returns:
        The first `Record` object in the file.

    Raises:
        FileNotFoundError: If the input file cannot be found.
        OSError: If an operating system error occurs while opening the file.
        ValueError: If no FASTA records are found in the file, or if there is
            text before the first header line.
    """
    iterator = parse(filename)
    try:
        record = next(iterator)
    except StopIteration:
        raise ValueError(f"No records found in file: '{filename}'") from None
    return record


def write(
    records: Record | Iterable[Record],
    destination: str | pathlib.Path | io.TextIOBase,
    wrap: int | None = DEFAULT_WRAP,
) -> int:
    """Writes FASTA records to a file or text handle.

    Args:
        records: a single `Record` or an iterable of records.
        destination: a filename, pathlib.Path, or writable text handle.
            Supports plain, gzip, and bzip2 files. An existing file is
            replaced only after all records have been written, so it is kept
            if an error occurs, and it can be the file the records are being
            parsed from. Supplied handles remain open.
        wrap: line length, default 80; use zero or None for no wrapping.

    Returns:
        The number of records written.

    Raises:
        TypeError: If `wrap` is not an integer or None, or if `records`
            contains an object that is not a `Record`.
        ValueError: If `wrap` is negative or the destination is a ZIP file.
        OSError: If an operating system error occurs while writing the file.

    Example:
    >>> record = Record(id="seq1", seq="ATCG")
    >>> write(record, "sequence.fasta")
    1
    >>> records = [record, Record(id="seq2", seq="GGTA")]
    >>> write(records, "sequences.fasta")
    2
    >>> records = to_dict(records)
    >>> write(records.values(), "sequences.fasta.gz")
    2
    """
    _check_wrap(wrap)
    if isinstance(records, Record):
        records = (records,)

    def write_records(handle):
        count = 0
        for record in records:
            if not isinstance(record, Record):
                raise TypeError("Expected Record objects in the iterable")
            handle.write(record.format(wrap=wrap))
            count += 1
        return count

    if isinstance(destination, (str, pathlib.Path)):
        compression_type = get_compression_type(destination)
        if compression_type == "zip":
            raise ValueError("ZIP output is not supported")
        opener = {"gz": gzip.open, "bz2": bz2.open}.get(
            compression_type, open
        )

        def write_file(path):
            with opener(path, "wt", encoding="utf-8", newline="\n") as handle:
                return write_records(handle)

        exists = os.path.exists(destination)
        if exists and not os.path.isfile(destination):
            # Special files (e.g. /dev/stdout) must be written to directly.
            return write_file(destination)

        # Follow symbolic links, so that the link itself is not replaced.
        target = os.path.realpath(destination)
        if exists:
            # Raise PermissionError if the file is read-only.
            with open(target, "r+b"):
                pass
        # Write to a temporary directory next to the target, then move the
        # finished file into place.
        with tempfile.TemporaryDirectory(
            prefix=".fastapy-", dir=os.path.dirname(target)
        ) as tmp_dir:
            tmp_path = os.path.join(tmp_dir, os.path.basename(target))
            count = write_file(tmp_path)
            if exists:
                shutil.copymode(target, tmp_path)
            os.replace(tmp_path, target)
        return count

    return write_records(destination)


def to_dict(records: Iterable[Record]) -> dict[str, Record]:
    """Turns an iterable of `Record` objects into a dictionary.

    Args:
        records: an iterable of `Record` objects.

    Returns:
        A dict mapping record id (key) to `Record` object (value).

    Raises:
        ValueError: If two records have the same id.

    Example:
    >>> import fastapy
    >>> record_dict = fastapy.to_dict(fastapy.parse("test.fasta"))
    >>> print(sorted(record_dict.keys()))
    ['ENO94161.1', 'NP_002433.1', 'sequence']
    >>> print(record_dict["ENO94161.1"].desc)
    RRM domain-containing RNA-binding protein
    >>> len(record_dict)
    3
    """
    d = {}
    for record in records:
        if record.id in d:
            raise ValueError(f"Duplicated id: '{record.id}'")
        d[record.id] = record
    return d


def get_compression_type(filename: str | pathlib.Path) -> str | None:
    """Returns the compression type of a file based on its extension.

    Args:
        filename: a name or pathlib.Path of a file containing FASTA sequences.

    Returns:
        "gz", "bz2" or "zip", or None for any other extension (plain text).
    """
    ext = pathlib.Path(filename).suffix.lower()
    return COMPRESSION_EXTENSIONS.get(ext)
