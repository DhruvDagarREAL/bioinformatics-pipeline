# bioinformatics-pipeline
a command line tool build in python for translating DNA/mRNA sequences into proteins, analyzing biochemical properties, batch-processing FASTA files, and checking genes for mutations.

## why i build this
I always found the biology tables and looking at DATA hard or to arrange them so i made this

## Installation

Clone the repository and install the required Python packages:

```bash
pip install -r requirements.txt
```

## How to Run and Use

Open your terminal in the folder containing `pipeline.py` and run any of the commands below depending on what you want to do.

### 1. Run the Built-In Sample Data
If you just want to test the tool without creating any files first, use the `--sample` flag:

```bash
python pipeline.py --sample --export all
```

### 2. Analyze a Single FASTA File or a Whole Folder
Pass the path to a specific `.fasta` file or a directory containing multiple FASTA files using `--input`:

```bash
# Process one multi-sequence file
python pipeline.py --input sequences.fasta --export csv

# Process every FASTA file inside a folder
python pipeline.py --input ./my_fasta_folder --export all
```

The `--export` flag accepts `csv`, `png`, or `all` (default is `all`). All generated files are saved automatically inside a local `output/` folder.

### 3. Check a Sequence for Mutations
Use `--ref` for your normal reference sequence and `--mut` for the mutated sequence you want to test:

```bash
python pipeline.py --ref ATGGCCATGGCGCCCUGA --mut ATGGCCGTGGCGCCCUGA
```

This will print an alignment map in your terminal, point out the exact position of any substitutions or length differences, and tell you whether the mutation is silent or changes the resulting amino acid chain.

### 4. View All Command Flags
To see a quick reminder of all available options in your terminal:

```bash
python pipeline.py --help
```
