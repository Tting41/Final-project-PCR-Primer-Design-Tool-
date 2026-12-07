"""Basic DNA utilities; Wallace approximation is documented in reference R2."""


def normalize_dna(sequence):
    """Normalize A/C/G/T input without deleting ambiguous bases."""
    if not isinstance(sequence, str):
        raise TypeError("DNA input must be a string.")
    cleaned = "".join(sequence.split()).upper()
    if not cleaned:
        raise ValueError("DNA sequence is empty.")
    for position, base in enumerate(cleaned, start=1):
        if base not in "ACGT":
            raise ValueError(
                f"Unsupported character {base!r} at sequence "
                f"position {position}. Only A/C/G/T are supported."
            )
    return cleaned


def parse_dna_text(text):
    """Return (name, sequence) from plain DNA or one FASTA record."""
    if not isinstance(text, str):
        raise TypeError("Input must be text.")
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise ValueError("Input is empty.")
    if lines[0].startswith(">"):
        name = lines[0][1:].strip()
        if not name:
            raise ValueError("FASTA header must contain a name.")
        sequence_lines = lines[1:]
    else:
        name = "input_sequence"
        sequence_lines = lines
    if any(line.startswith(">") for line in sequence_lines):
        raise ValueError("Only one FASTA record is supported.")
    sequence = normalize_dna("".join(sequence_lines))
    return name, sequence


def reverse_complement(sequence):
    """Return the reverse complement written 5' to 3'."""
    sequence = normalize_dna(sequence)
    translation = str.maketrans("ACGT", "TGCA")
    return sequence.translate(translation)[::-1]


def gc_percent(sequence):
    """Return GC content as a percentage."""
    sequence = normalize_dna(sequence)
    gc_count = sequence.count("G") + sequence.count("C")
    return 100.0 * gc_count / len(sequence)


def wallace_tm(sequence):
    """R2: approximate Tm = 2(A+T) + 4(G+C), in degrees Celsius."""
    sequence = normalize_dna(sequence)
    at_count = sequence.count("A") + sequence.count("T")
    gc_count = sequence.count("G") + sequence.count("C")
    return float(2 * at_count + 4 * gc_count)


def complementarity_metrics(first, second):
    """Project-defined ungapped contiguous-complementarity diagnostics."""
    first = normalize_dna(first)
    second_rc = reverse_complement(second)
    longest = 0
    longest_terminal = 0
    for shift in range(-(len(second_rc) - 1), len(first)):
        start = max(0, shift)
        stop = min(len(first), shift + len(second_rc))
        run_length = 0
        touches_3prime = False
        for i in range(start, stop):
            j = i - shift
            if first[i] != second_rc[j]:
                run_length = 0
                touches_3prime = False
                continue
            run_length += 1
            touches_3prime = (
                touches_3prime
                or i == len(first) - 1
                or j == 0
            )
            longest = max(longest, run_length)
            if touches_3prime:
                longest_terminal = max(longest_terminal, run_length)
    return {
        "longest_run": longest,
        "longest_3prime_run": longest_terminal,
    }
