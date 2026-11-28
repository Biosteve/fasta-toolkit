
"""fasta_tools: a small FASTA toolkit in plain Python (parse, validate, GC, ORF, TSV)."""

# ===== Codon table (standard genetic code, 64 codons) =====
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = dict(zip([a + b + c for a in bases for b in bases for c in bases], aas))
# len(CODON_TABLE) → 64; CODON_TABLE["ATG"] → 'M'; CODON_TABLE["TAA"] → '*'


# ===== Sequence functions =====
def gc_content(seq):
    """Return GC % of a DNA sequence."""
    seq = seq.strip().upper()
    gc = seq.count("G") + seq.count("C")
    return gc / len(seq) * 100


def gc_content_strict(seq):
    """Return GC % of seq. Raise ValueError if seq is not valid DNA."""
    seq = seq.strip().upper()
    if not is_valid_dna(seq):
        raise ValueError(f"Invalid DNA: {seq}")
    gc = seq.count("G") + seq.count("C")
    return gc / len(seq) * 100


def reverse_complement(seq):
    """Return the reverse complement."""
    seq = seq.strip().upper()
    return seq.translate(str.maketrans("ATGC", "TACG"))[::-1]


def is_valid_dna(seq):
    """True if seq contains only A/C/G/T."""
    for base in seq:
        if base not in "ACGT":
            return False
    return True


def clean_reads(reads):
    """Strip + uppercase every read, keep only valid DNA."""
    good = []
    for read in reads:
        read = read.strip().upper()
        if is_valid_dna(read):
            good.append(read)
    return good


def gc_report(reads):
    """Return a list of (read, gc) tuples for the clean reads."""
    report = []
    for read in clean_reads(reads):
        gc = round(gc_content(read), 1)
        report.append((read, gc))
    return report


def translate(orf, table):
    """Translate codon by codon until a stop codon (*)."""
    protein = ""
    for i in range(0, len(orf) - 2, 3):
        aa = table.get(orf[i:i+3], "X")
        if aa == "*":
            break
        protein += aa
    return protein


def first_orf(seq, table):
    """Translate from the first ATG to the first stop codon. '' if no ATG."""
    start = seq.find("ATG")
    if start == -1:
        return ""
    return translate(seq[start:], table)


# ===== FASTA files =====
def get_id(header):
    """'>NM_000546.6 Homo sapiens TP53 mRNA' → 'NM_000546.6'"""
    return header[1:].split()[0]


def parse_fasta(filename):
    """Return {seq_id: sequence} for a (multi-line) FASTA file."""
    records = {}
    with open(filename) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                seq_id = get_id(line)
                records[seq_id] = ""
            elif line:
                records[seq_id] += line.upper()
    return records


def safe_parse(filename):
    """Parse a FASTA file; return {} with a message if the file is missing."""
    try:
        return parse_fasta(filename)
    except FileNotFoundError:
        print(f"File not found: {filename}")
        return {}


def count_headers(filename):
    """Return how many header lines (starting with '>') a FASTA file has."""
    n = 0
    with open(filename) as f:
        for line in f:
            if line.startswith(">"):
                n += 1
    return n


def fasta_report(filename):
    """Return a list of (id, length, gc) tuples for every record in a FASTA file."""
    fasta = parse_fasta(filename)
    report = []
    for seq_id, seq in fasta.items():
        gc = round(gc_content(seq), 1)
        report.append((seq_id, len(seq), gc))
    return report


# ===== Working with FastaRecord objects =====
def load_records(filename):
    """Return a list of FastaRecord objects from a FASTA file ([] if missing)."""
    records = []
    for seq_id, seq in safe_parse(filename).items():
        records.append(FastaRecord(seq_id, seq))
    return records


def gc_table(filename):
    """Return {seq_id: gc} for every record in a FASTA file."""
    return {rec.seq_id: rec.gc() for rec in load_records(filename)}


def gc_rich_ids(filename, min_gc=50):
    """Return the IDs of records with GC % >= min_gc."""
    return [rec.seq_id for rec in load_records(filename) if rec.gc() >= min_gc]


def check_records(records):
    """Print OK / the error for each record; return how many are valid DNA."""
    valid = 0
    for rec in records:
        try:
            gc_content_strict(rec.seq)
            valid += 1
            print(f"{rec.seq_id}: OK")
        except ValueError as e:
            n_count = rec.seq.count("N")
            print(f"{rec.seq_id}: {n_count} N -> {e}")
    return valid


def write_results(records, filename):
    """Write one TSV row per record. Return the number of rows written."""
    with open(filename, "w") as out:
        out.write("seq_id\tlength\tgc\tn_count\tvalid\tprotein_len\n")
        n = 0
        for rec in records:
            protein = first_orf(rec.seq, CODON_TABLE)
            out.write(f"{rec.seq_id}\t{rec.length()}\t{rec.gc()}\t"
                      f"{rec.seq.count('N')}\t{is_valid_dna(rec.seq)}\t{len(protein)}\n")
            n += 1
    return n


# ===== Classes (parent above child) =====
class FastaRecord:
    """One FASTA record: ID + cleaned sequence."""

    def __init__(self, seq_id, seq):
        self.seq_id = seq_id
        self.seq = seq.strip().upper()

    def length(self):
        """Return the sequence length in bp."""
        return len(self.seq)

    def gc(self):
        """Return GC % rounded to 1 decimal."""
        return round(gc_content(self.seq), 1)

    def __str__(self):
        """Return a one-line summary, e.g. 't1: 7 bp, 71.4% GC'."""
        return f"{self.seq_id}: {self.length()} bp, {self.gc()}% GC"


class DnaRecord(FastaRecord):
    """A FASTA record that is DNA: adds reverse_complement()."""

    def reverse_complement(self):
        """Return the reverse complement of the sequence."""
        return self.seq.translate(str.maketrans("ATGC", "TACG"))[::-1]


# ===== Self-tests: run only with `python fasta_tools.py`, skipped on import =====
if __name__ == "__main__":
    assert len(CODON_TABLE) == 64, len(CODON_TABLE)
    assert FastaRecord("t1", "atgccgg").length() == 7
    assert FastaRecord("t1", "atgccgg").gc() == 71.4
    assert str(FastaRecord("t1", "atgccgg")) == "t1: 7 bp, 71.4% GC"
    assert DnaRecord("x", "AACG").reverse_complement() == "CGTT"
    assert first_orf("CCATGGCCTTTTAAGG", CODON_TABLE) == "MAF"
    assert first_orf("CCCGGG", CODON_TABLE) == ""
    print("fasta_tools self-test passed")
