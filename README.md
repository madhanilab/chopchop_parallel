# chopchop_parallel

DRAFT — bullet points to be rewritten.

Parallel wrapper around CHOPCHOP for designing a genome-wide sgRNA library in
*Cryptococcus neoformans* var. *grubii* H99 (CNA3 assembly).

## Overview
- `generate_sg_library.py` (Python 3) runs one CHOPCHOP job per gene across threads, then filters and ranks the guides
- CHOPCHOP itself runs under Python 2.7, so `chopCall.sh` activates a separate venv for each call
- yes, two interpreters. CHOPCHOP is Python 2.7 only and life is short
- guide search window is the CDS span (introns included) — intentional, the library targets large insertions rather than frameshifts

## Repo layout
```
scripts/      the pipeline
data/         gene tables
environment/  pinned dependencies
run/          driver scratch space + output CSV (created empty)
chopchop/     ← you clone this            (not distributed)
env_chopchop/ ← you create this venv      (not distributed)
cna3_genome/  ← you build these indexes   (not distributed)
```
All paths in the scripts are anchored to the script's own location, so with
this layout nothing needs editing. `config_local.json` is the one exception
(see step 5).

## Setup

1. **Clone CHOPCHOP at the commit used here** (into the repo root, as `chopchop/`):
   ```
   git clone https://github.com/JokingHero/chopchop.git
   cd chopchop && git checkout bf88f13e387d13256756c063f3471efc62871782 && cd ..
   ```
   - originally cloned from bitbucket.org/valenlab/chopchop, which is gone; GitHub is the surviving source
   - bundled bowtie 1.2.2 and primer3 2.2.2 are used as-is

2. **CHOPCHOP environment** (Python 2.7, as `env_chopchop/`):
   ```
   python2.7 -m virtualenv env_chopchop
   ./env_chopchop/bin/python -m pip install -r environment/requirements_chopchop_py27.txt
   ```
   - Python 2.7 is no longer packaged on recent Ubuntu; conda still has it: `conda create -n py27 python=2.7 virtualenv`
   - biopython must stay <1.78 (CHOPCHOP imports `Bio.Alphabet`, removed in 1.78)
   - Keras/Theano are not needed for DOENCH_2016 scoring

3. **Driver environment** (Python 3.8+):
   ```
   pip install -r environment/requirements_generate_sg_library_py38.txt
   ```
   - numpy is not pinned; 1.24.4 is tested to work with pandas 1.2.2

4. **Build the genome indexes** into `cna3_genome/`:
   - assembly: NCBI GCA_000149245.3 (CNA3) — TODO: add download command / URL
   ```
   mkdir -p cna3_genome/2bit
   faToTwoBit GCA_000149245.3_CNA3_genomic.fna cna3_genome/2bit/cna3.2bit
   chopchop/bowtie/bowtie-build GCA_000149245.3_CNA3_genomic.fna cna3_genome/cna3
   cp data/CNA3_clean.genetable cna3_genome/cna3.gene_table
   ```
   - the `cna3.*` naming matters: the pipeline passes `-G cna3`
   - UCSC tools: `conda install -c bioconda ucsc-fatotwobit ucsc-gtftogenepred`

5. **Write CHOPCHOP's config** (the only step that needs absolute paths — CHOPCHOP loads it from its own directory):
   ```
   sed "s|__REPO__|$(pwd)|g" scripts/config_local.json.template > chopchop/config_local.json
   ```

## Running
```
python3 scripts/get_longest_from_genetable.py    # data/CNA3.genetable -> data/CNA3_clean.genetable
python3 scripts/generate_sg_library.py           # -> run/sgRNA_library.csv
```

## Gene table prep
- `data/CNA3.genetable` was built from the GCA_000149245.3 GTF:
  - TODO: confirm exact command, e.g. `gtfToGenePred -genePredExt -geneNameAsName2 GCA_000149245.3_CNA3_genomic.gtf CNA3.genePred`
  - then add the header line per the CHOPCHOP tutorial
- `get_longest_from_genetable.py` then:
  - removes non-coding entries (cdsStart == cdsEnd)
  - collapses isoforms (`CNAG_XXXXXT0`, `T1`, ...) to the one with the longest CDS
  - ties: first isoform encountered wins
  - 9,177 transcripts -> 6,963 genes

## Settings in generate_sg_library.py
Defaults are set to what produced the published library:

| Setting | Value | Meaning |
|---|---|---|
| `limit` | 10 | guides kept per gene, by CHOPCHOP rank |
| `adjust_frame` / `adjust_amt` | True / 0.20 | drop the 3'-most 20% of each CDS from the search window |
| `filter_mm0` | True | require no other perfect-match site in the genome |
| `filter_polT` | True | drop guides containing TTTT |
| `use_coordinates` | True | target `chr:cdsStart-cdsEnd` rather than gene names |
| `filter_A_G` | False | would keep only guides starting with A/G (U6 promoter) |
| CHOPCHOP flags | `-filterSelfCompMax 0 -scoringMethod DOENCH_2016` | |

## Known issues (not fixed)
- the efficiency column is truncated: `line[:-2]` in `clean_output` strips the last two characters of the score (e.g. `58.`), because `splitlines()` has already removed the newline. Guide *ranking* is unaffected — it comes from CHOPCHOP's own rank
- `subprocess.Popen` does not capture stderr, so the `error` check never fires; CHOPCHOP failures are only caught via empty/short output
- `os.chdir` is called inside worker threads, which share one working directory; each subprocess also gets an explicit `cwd=`, which limits the impact
- `parse_genetable_tx` and the `SeqIO` import are unused; `dir` and `set` shadow builtins
- re-running the pipeline today yields a somewhat larger candidate pool than the 2021 run, so the published library is a subset of what this code now produces. Every published guide is reproduced, with identical metrics; the cause appears to be the genome/bowtie index rather than the code

## TODO
- `name2` (gene name) column is empty: the NCBI GTF has no `gene_name` attribute, so target genes by transcript ID (e.g. `CNAG_04548T0`)
- decide whether `sgRNA_library.csv` ships here or only as paper supplementary
- citation for CHOPCHOP (Labun et al. 2019, NAR)
- license
