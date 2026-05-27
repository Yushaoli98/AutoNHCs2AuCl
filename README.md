# NHC-Gen

A high-throughput pipeline for generating NHC-AuCl metal complex structures from tagged SMILES. Built for parallel execution on multi-core (up to 220+ core) machines.

## Workflow

```
SMILES ([C:999] tagged)  →  3D conformer (RDKit ETKDG)  →  NHC optimization (xTB)
  →  Buried Volume direction analysis  →  AuCl attachment  →  Complex optimization (xTB)
  →  Final .xyz structure
```

## Requirements

- Python >= 3.10
- [xTB](https://github.com/grimme-lab/xtb) (in PATH)
- RDKit, NumPy, pandas, SciPy

### Install dependencies

```bash
# Conda (recommended)
conda env create -f environment.yml
conda activate nhc-gen

# Or pip
pip install -e .
```

## Usage

```bash
# From installed package
nhc-gen input.csv -o ./output --workers 200

# Or via python -m
python -m nhc_gen input.csv -o ./output --workers 200
```

### Input CSV format

The input CSV must contain two columns:

| Column  | Description                                |
|---------|--------------------------------------------|
| `ID`    | Unique identifier for each molecule        |
| `SMILES`| NHC SMILES with [C:999] marking carbene C  |

Example:
```csv
ID,SMILES
NHC001,CN1C=[C:999]N(C)C1
```

### Arguments

| Argument           | Default     | Description                         |
|--------------------|-------------|-------------------------------------|
| `input_csv`        | (required)  | Path to input CSV file              |
| `-o, --output-dir` | `./output`  | Output directory                    |
| `-w, --workers`    | `cpu-10`    | Number of parallel workers          |
| `--au-c-dist`      | `1.98`      | Au-C distance (Å)                   |
| `--cl-dist`        | `2.30`      | Cl-Au distance (Å)                  |
| `--num-dirs`       | `200`       | Fibonacci sphere directions         |
| `--method`         | `gfn2`      | xTB method (gfn1/gfn2)              |
| `--charge`         | `0`         | Molecular charge                    |
| `--uhf`            | `0`         | Unpaired electrons                  |
| `--debug`          | `false`     | Enable verbose logging              |

## Output

```
output/
├── {ID}_opt.xyz       # Optimized NHC-AuCl structure
├── atom_indices.csv   # Index mapping: carbene_C, Au, Cl
└── errors.csv         # Failed entries (if any)
```

## Project structure

```
nhc-gen/
├── pyproject.toml          # Package metadata & entry points
├── environment.yml         # Conda environment
├── README.md
├── LICENSE
├── data/
│   └── sample_input.csv    # Example input
├── scripts/
│   └── run.py              # Dev entry point
└── src/
    └── nhc_gen/
        ├── __init__.py
        ├── __main__.py     # CLI entry: `python -m nhc_gen`
        ├── config.py       # CLI argument parsing
        ├── molecule.py     # RDKit operations
        ├── xtb.py          # xTB subprocess wrapper
        ├── xyz.py          # XYZ file I/O
        ├── direction.py    # Buried Volume analysis
        ├── complex.py      # AuCl geometry generation
        └── pipeline.py     # Parallel orchestration
```

## Performance notes

- Each xTB process is pinned to a single thread (`OMP_NUM_THREADS=1`) to prevent CPU oversubscription
- Temporary files use `/dev/shm` (RAM-backed tmpfs) to eliminate disk I/O during xTB optimization
- Intermediate XYZ files are not written — only the final optimized structure is saved
