# PCR Primer Design Tool

EN.540.635 Software Carpentry, final project.

This tool searches for PCR primer pairs around a selected region in one DNA
sequence. The computational core generates, filters, and ranks candidates;
the local web interface displays the results and exports reports.
It is intended for teaching, not validated experimental primer design.

## Requirements

- Python 3.10+
- A browser for the web interface

Only the Python standard library is required. No package installation or
internet connection is needed for the included examples and tests.
Keep all project files together in the repository root.

## Usage

### Local Demo and FASTA Files

From the project root, run:

```bash
python3 demo.py
```

This uses a reproducible 180-base synthetic sequence and target 61–120. It
prints a summary and writes `demo_result.json`. Expected default results are
5678 passing pairs, 5 returned pairs, and a first pair with penalty 1.0 and a
137 bp product. This is a software example, not a real gene or PCR simulation.

To read a downloaded single-record FASTA file instead:

```bash
python3 demo.py --fasta input.fasta --start 101 --end 200 --output result.json
```

Replace the filename and coordinates. The input file must already exist.
The selected target needs sufficient sequence on both sides. An existing
output with the same name is overwritten.

### Web Interface and FASTA Ranking

```bash
python3 app.py
```

1. Open **http://127.0.0.1:8000** in a browser.
2. Open a FASTA file in a text editor and copy its entire contents, including
   the `>` header, into **DNA sequence or FASTA**. The form accepts pasted text,
   not direct file uploads.
3. Enter **Target start** and **Target end**, using one-based inclusive
   coordinates. For the included `example.fasta`, use **61** and **120**.
4. Click **Run design** to calculate and rank candidates. The smallest penalty
   appears first. Select a pair and click **View map** to change the map.
5. Use **CSV**, **JSON**, or **HTML report** to download results.

**Open demo** displays the saved `demo_result.json`; it does not recompute a
new design. **Run design** calls the core using the submitted sequence.
If port 8000 is busy, run `python3 app.py --port 8001`. Press **Control+C** in
the terminal to stop the server. The local server retains 16 recent runs in
memory; restarting it clears that history.

### Optional FASTQ Conversion

The core does not read FASTQ directly. Extract one explicitly selected read:

```bash
python3 fastq_to_fasta.py reads.fastq selected_read.fasta --record 1
python3 demo.py --fasta selected_read.fasta --start 61 --end 100 --output read_result.json
```

The resulting FASTA can also be pasted into the web form. Adjust the target
to the selected read; the example needs at least 118 bases for an 18-base right
flank. The helper supports unwrapped four-line FASTQ and `.fastq.gz`/`.fq.gz`
[3], refuses existing output files, and discards quality scores. It performs
no quality filtering, correction, read merging, or assembly. Read coordinates
are not chromosome coordinates. For biological targets, prefer suitable
reference or independently quality-checked consensus sequences.

## How It Works

| Part | Files | Purpose |
|---|---|---|
| Sequence utilities | `dna_utils.py` | Parse input; calculate reverse complements, GC, Tm, and complementarity |
| Data models | `models.py` | Store primers and validate settings |
| Design core | `primer_design.py` | Generate, filter, pair, and rank candidates |
| Web controller | `app.py` | Receive inputs, call the core, and serve results/downloads |
| Presentation | `results.py`, `style.css` | Display tables and position maps; export CSV, JSON, and HTML |
| Command-line runner | `demo.py` | Run the same core using synthetic or FASTA input |
| Input preparation | `fastq_to_fasta.py` | Optionally extract one FASTQ read |

The web controller calls:

```python
result = design_primers(text=sequence_text, target_start=start, target_end=end)
```

The core returns a JSON-compatible dictionary containing `pairs`, `target`,
`settings`, `messages`, `warnings`, and `counts`. The web layer displays and
exports this response without rescoring or reranking. The map covers the
selected primers and target, not necessarily the entire template.

Input may be plain DNA or one FASTA record. Whitespace and lowercase are
normalized. Empty input, ambiguous bases such as `N`, multiple records,
invalid coordinates, and sequences above 10,000 bases are rejected.
User coordinates are one-based and inclusive; internal slices are zero-based
and half-open. Both oligos are reported 5′ to 3′. The reverse primer is the
reverse complement of its reference binding segment. Product length includes
both binding intervals, which must lie outside the target.

## Filtering and Scoring

The default design conditions are:

| Condition | Default |
|---|---|
| Primer length | 18–20 nt; preferred 20 nt |
| GC content | 35–65% |
| Estimated Tm | 50–64°C; preferred 60°C |
| Maximum pair Tm difference | 4°C |
| Product length | 80–300 bp |
| Search window | Up to 60 bases per flank |
| Returned results | Up to 5 pairs |

Candidates pass GC/Tm filters, then pairs pass product-size/Tm-difference
filters. Feasible pairs are ranked using a simplified subset of Primer3's
penalty framework [1]:

`single penalty = w_length × |length − optimal_length| + w_tm × |Tm − optimal_Tm|`

`pair penalty = forward penalty + reverse penalty`

Both weights default to 1.0, matching the corresponding documented deviation
weights. Lower means closer to the specified preferences, not a higher PCR
success probability. Coordinates break ties deterministically; primer reuse
is allowed. Other bounds and search caps are project settings, not universal
experimental recommendations. Advanced settings use `DesignConfig` through
the Python API; the current web form uses defaults.

Tm uses the Wallace approximation, `2(A + T) + 4(G + C)` in °C [2]. Candidate
lengths are restricted to 14–20 nt for this teaching model. Salt, mismatch,
and oligo-concentration corrections are omitted. Tm is not a recommended
annealing temperature; the program does not call or reproduce full Primer3.

GC and pair Tm difference are constraints, not added penalty terms.
Self- and cross-complementarity report project-defined ungapped contiguous-run
counts, including runs involving an actual 3′ end. They do not affect ranking
and are not free-energy estimates or validated dimer-risk thresholds.
Hairpins, full template off-target scans, and genome-wide specificity checks
are not implemented. If nothing passes, the program reports no candidates
and filtering counts without relaxing constraints.

## Output and Tests

The browser shows candidate rows, the selected map, parameters, messages,
warnings, and counts. CSV contains all returned candidates; JSON preserves the
full response including template DNA. HTML reports include inline styling and
open offline. The bundled `demo_result.json` matches `example.fasta` and target
61–120. Tests use separate synthetic fixtures. For public input sequences,
record the accession/version, database, download date, and selected target.

Run the complete test suite from the project root:

```bash
python3 -m unittest discover -v
```

The suite contains 55 test methods across `test_core.py`,
`test_fastq_to_fasta.py`, `test_app.py`, and `test_integration.py`. It covers
known answers, invalid inputs, coordinates, ranking, conversion, and actual
local HTTP requests through the core and exports. Passing tests validates
covered software behavior, not experimental PCR performance.

## References

1. Untergasser A, et al. Primer3—new capabilities and interfaces.
   *Nucleic Acids Research*. 2012;40(15):e115.
   https://doi.org/10.1093/nar/gks596.
   [Primer3 manual](https://primer3.org/manual.html), section 19 and the
   length/Tm deviation parameters.
2. [Biopython MeltingTemp documentation: Tm_Wallace](https://biopython.org/docs/1.82/api/Bio.SeqUtils.MeltingTemp.html).
   Reference for the Wallace formula and its approximate 14–20 nt range;
   Biopython is not a dependency.
3. [NCBI SRA File Format Guide](https://www.ncbi.nlm.nih.gov/sra/docs/submitformats/).
   Reference for FASTQ record structure and quality information.

## Authors and Contributions

Tingting Li is responsible for sequence processing, candidate generation and
pairing, filtering, scoring, and core-module tests.

Junying Yu is responsible for the web interface, result tables, primer-position
visualization, report export, styling, and interface tests.

Both members contribute to integration, documentation, and the presentation.
