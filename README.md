# Liftover — Genomic Coordinate Liftover Pipeline
## Version 1.0.0
 
> Converts CNV segment coordinates from GRCh37/NCBI36 to GRCh38 for integration between OGT CytoSure and Bionano Access VIA.
 
---
 
## Overview
 
This pipeline converts CytoSure genomic coordinates from NCBI36 and GRCh37 to GRCh38 using UCSC LiftOver, before merging the lifted coordinates back onto the original dataset. The output preserves the original row order and records the success or failure of each liftover.

 
This pipeline handles three categories of input row:
 
| Category | Description | Outcome |
|---|---|---|
| GRCh37 rows | Valid segments on GRCh37 build | Sent to UCSC LiftOver → GRCh38 coordinates |
| NCBI36 rows | Valid segments on NCBI36 build | Sent to UCSC LiftOver separately → GRCh38 coordinates |
| Invalid rows | Segments where start > end | Filtered before liftover, reason recorded in output |
 
All three categories are merged back into a single output file preserving the original row order, with three additional columns: `new_start`, `new_end`, and `success`.
 
---
 
## Requirements

### Conda environment

A conda environment file is provided. To create and activate the environment:

```bash
conda env create -f environment.yml
conda activate [env_name]
```
 
### Chain files
 
The following chain files are required:
 
| Conversion | Chain file |
|---|---|
| GRCh37 → GRCh38 | `hg19ToHg38.over.chain.gz` |
| NCBI36 → GRCh38 | `hg18ToHg38.over.chain.gz` |
 
Download NCBI36:
```bash
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz
```
Download GRCh37:
```bash
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
```
 
Chain files should be placed in: `liftover/data/`
 
---
 
## Project Structure
 
```
liftover/
├── modules/
│   ├── config.py                   # All file paths and configurable parameters
│   ├── pre_parser.py               # Validates input, splits by buildId, filters invalid rows
│   ├── ucsc_liftover.py            # Runs UCSC LiftOver for GRCh37 and NCBI36 populations
│   └── post_parser.py              # Merges mapped/unmapped/invalid rows back onto original
├── data/
│   └── [input file]                # Original CNV segment file (GRCh37 + NCBI36 rows)
├── outputs/                        # Output files including ucsc liftover files and final output with new coordinates added
├── tests/
│   ├── test_integrate/             
│   └── test_unit/   
│       ├── test_pre_parser.py      # Tests functions in pre_parser.py
│       ├── test_post_parser.py     # Tests functions in post_parser.py
│       └── test_ucsc_liftover.py   # Tests functions in ucsc_liftover.py
├── main.py                         # Main script to run all parts of the liftover
├── environment.yaml                # Conda environment file
└── README.md                       
```
 
---
 
## Configuration
 
All file paths and parameters are set in `config.py`. Edit this file before running.
 
```python
# Input
ORIGINAL_CSV    = "data/[your input file]"

#for ucsc_liftover 
CHAIN_FILE_36 = "data/[your NCBI36 chain file]"
CHAIN_FILE_37 = "data/[your GRCh37 chain file]"

GRCh37_BED = "data/CytoSure_Legacy_GRCh37_ucsc.bed"
NCBI36_BED = "data/CytoSure_Legacy_GRCh37_ucsc.bed"
 
# LiftOver outputs — NCBI36
MAPPED_BED_36   = "data/output/mapped_36.bed"
UNMAPPED_BED_36 = "data/output/unmapped_36.bed"

MAPPED_BED_37   = "data/output/mapped_37.bed"
UNMAPPED_BED_37 = "data/output/unmapped_37.bed"
 
# Pre-filtered invalid rows
REMOVED_VARIANTS = "data/output/removed_invalid.txt"

# Final output
OUTPUT_FILE     = "data/output/liftover_results.tsv"
```
 
---
 
## Usage
 
Run each module in order:
 
### Step 1 — Pre-parser
 
Validates the input file, filters rows where start > end, and splits valid rows into GRCh37 and NCBI36 BED files ready for liftover.
 
```bash
python -m modules.preparser
```
 
Outputs:
- `[grch37 bed file]` — GRCh37 rows in BED4 format
- `[ncbi36 bed file]` — NCBI36 rows in BED4 format
- `removed_invalid.txt` — rows filtered out before liftover (start > end)
---
 
### Step 2 — UCSC LiftOver
 
Runs UCSC LiftOver for both build populations. 
 
```bash
python -m modules.ucsc_liftover
```
 
This calls LiftOver with the appropriate chain file for each population and writes mapped and unmapped output files for both. Liftover threshold set to 0.95.
 
---
 
### Step 3 — Post-parser
 
Merges all outputs (mapped GRCh37, unmapped GRCh37, mapped NCBI36, unmapped NCBI36, invalid rows) back onto the original input file and writes the final result.
 
```bash
python -m modules.post_parser
```
 
---

## Performance Expectations

The pipeline has been tested using the full CytoSure Legacy dataset.

Expected performance:

| Metric | Expected |
|---------|----------|
| Supported genome builds | NCBI36 and GRCh37 |
| Input size | Up to approximately 300,000 CNV segments |
| Runtime | Approximately 15 seconds |
| Memory usage | < X GB RAM |
| Output rows | Equal to input rows |

The post-parser performs a row count sanity check. Any mismatch between input and output row counts should be investigated before downstream use.

## Output
 
The output file (`liftover_results.tsv`) contains all original columns plus three additional columns appended to the right:
 
| Column | Description |
|---|---|
| `new_start` | Lifted GRCh38 start coordinate (blank if failed) |
| `new_end` | Lifted GRCh38 end coordinate (blank if failed) |
| `success` | `"Yes"` if successfully lifted, otherwise the reason for failure |
 
### Possible values of `success`
 
| Value | Meaning |
|---|---|
| `Yes` | Successfully lifted to GRCh38 |
| `Deleted in new` | Region deleted in GRCh38 |
| `Split in new` | Segment spans a structural difference between builds |
| `Partially deleted in new` | Part of the segment is deleted in GRCh38 |
| `Removed before liftover - start coordinate greater than end coordinate` | Invalid row filtered before liftover |
| `Unknown - not found in mapped or unmapped output` | Row not accounted for — investigate |
 
---
 
## Logging
 
Each module writes to the console using Python's `logging` module. Log output includes row counts, success/failure breakdowns, and any warnings (e.g. row count mismatches between input and output).
 
A row count mismatch warning should always be investigated before the output is used downstream.
 
---
 
## Known Limitations
 
- **Split segments:** UCSC LiftOver may produce multiple output rows for a single input row when a segment spans a structural difference between builds. [Describe how your pipeline currently handles this — flags it, picks one row, etc.]
- **UniqueID duplication:** UniqueID values are not guaranteed to be unique in the input file. The pipeline handles this using occurrence-based positional matching rather than a simple ID merge. Row order within the mapped and unmapped files must be preserved for this to work correctly — do not sort these files.
- **NCBI36 coverage:** [Add any notes about gaps in the hg18ToHg38 chain file coverage if relevant.]
---
 
## Development
 
### Running tests
 
```bash
pytest tests/
```
### Unit test results 
Unit tests cover:

- Input file loading
- Coordinate validation
- BED file generation
- Parsing mapped LiftOver output
- Parsing unmapped LiftOver output
- Loading removed variants
- Duplicate UniqueID handling using occurrence indexing
- Merge logic
- UCSC LiftOver command construction
- Final output generation

```bash
tests/test_unit/test_post_parser.py ......      

tests/test_unit/test_pre_parser.py ......

tests/test_unit/test_ucsc_liftover.py ..    

----------- coverage: platform linux, python 3.7.0-final-0 -----------
Name                       Stmts   Miss  Cover
----------------------------------------------
modules/__init__.py            0      0   100%
modules/config.py             21      0   100%
modules/post_parser.py       124     22    82%
modules/pre_parser.py         47      8    83%
modules/ucsc_liftover.py      22      2    91%
----------------------------------------------
TOTAL                        214     32    85%


=========================== 14 passed in 0.45s ============================
```

### System testing

System testing consisted of:

- Running the pipeline on the complete CytoSure Legacy dataset.
- Verifying that all output files were generated.
- Confirming that the number of output rows matched the input.
- Confirming that original row ordering was preserved.
- Manually validating a subset of lifted coordinates against the UCSC LiftOver web application (see table below).

```bash 
          Variant         |    Liftover UCSC pipeline    |   Online UCSC liftover    | Assembly | Correct? 
-----------------------------------------------------------------------------------------------------------
chr23:48202303-48703238   |        Deleted in new        |      Deleted in new       |  NCBI36  |   Y
chr19:4465048-4672880     |     chr19:4514035-4721868    |   chr19:4514035-4721868   |  NCBI36  |   Y
chr6:32071799-32116476    |     chr6:31996043-32040720   |   chr6:31996043-32040720  |  NCBI36  |   Y
chr11:118307081-118308484 |   chr11:118436366-118437769  | chr11:118436366-118437769 |  GRCh37  |   Y
chr16:32573812-33298192   | 	chr16:32562491-33495725  | 	chr16:32562491-33495725  |  GRCh37  |   Y
chr17:18874074-19107073   |  	chr17:18970761-19203760  | 	chr17:18970761-19203760  |  GRCh37  |   Y
chr15:28680970-28726651   |     chr15:28435824-28481505  |  chr15:28435824-28481505  |  GRCh37  |   Y
chr23:809124-907850       |        Deleted in new        |      Deleted in new       |  GRCh37  |   Y
chr8:7113655-7881316      |   Partially deleted in new   | Partially deleted in new  |  GRCh37  |   Y
chr15:20686202-22746289   |         Split in new         |       Split in new        |  GRCh37  |   Y
chr10:48965641-49069423   |  	chr10:47566716-47672101  | 	chr10:47566716-47672101  |  GRCh37  |   Y
chr17:19077812-19107073   |  	chr17:19174499-19203760  | 	chr17:19174499-19203760  |  GRCh37  |   Y
chr4:69718257-70667852    |  	chr4:68852539-69802134   | 	chr4:68852539-69802134   |  GRCh37  |   Y
chr24:27006932-27021661   |        Deleted in new        |      Deleted in new       |  GRCh37  |   Y
```

### Code style
   
```bash
flake8 modules/
```
 
---
 
## Acceptance Criteria

The following acceptance criteria have been met.

| Requirement | Status |
|------------|--------|
| Converts NCBI36 coordinates to GRCh38 | ✅ |
| Converts GRCh37 coordinates to GRCh38 | ✅ |
| Preserves original row order | ✅ |
| Records successful LiftOver coordinates | ✅ |
| Records LiftOver failure reasons | ✅ |
| Records rows removed prior to LiftOver | ✅ |
| Unit tests implemented | ✅ |
| Unit test coverage >80% | ✅ (85%) |
| System testing completed | ✅ |
| Manual validation completed against UCSC LiftOver | ✅ |
| Code style checked using flake8 | ✅ |
---

## Authors
 
Rebecca Sizer — NBT Genomics / Bioinformatics, 2026
 
---

## References
 
- UCSC LiftOver: https://genome.ucsc.edu/cgi-bin/hgLiftOver
- Chain file documentation: https://genome.ucsc.edu/goldenPath/help/chain.html
