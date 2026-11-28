import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
from io import StringIO
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from rich.console import Console
from rich.table import Table

# (can you skip this?) lib-imp cant skip, argparse reads terminal flags like --input, PairwiseAligner compares two genes
console = Console()

# built in sample data so --sample works right away
sample = """>Gene_Alpha_Human
ATGGCCATGGCGCCCAGAACTGAGATCAATAGTACCCGTATTAACGGGTGA
>Gene_Beta_Variant
ATGTTCGTTAACCGTAAGCTGATCGATCGATCGATCGATCGATCGATCTAA
>Gene_Gamma_Fragment
ATGCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCGATCUGA
"""

# 1. setup command line flags so you can run one-line commands without menus
parser = argparse.ArgumentParser(description="Local CLI Bioinformatics Tool")
parser.add_argument("--input", help="Path to a single .fasta file OR a whole folder of .fasta files")
parser.add_argument("--sample", action="store_true", help="Run built-in sample sequences")
parser.add_argument("--export", choices=["csv", "png", "all"], default="all", help="Choose what to save in output folder")
parser.add_argument("--ref", help="Healthy reference DNA/mRNA sequence for mutation check")
parser.add_argument("--mut", help="Mutated sample DNA/mRNA sequence to compare against reference")

args = parser.parse_args()

# --- FEATURE 2: MUTATION & SEQUENCE ALIGNMENT ENGINE ---
if args.ref and args.mut:
    ref_seq = Seq(args.ref.strip().upper())
    mut_seq = Seq(args.mut.strip().upper())

    console.print("\n[bold cyan]Mutation & Sequence Alignment Check[/bold cyan]")

    # align the two sequences using Biopython PairwiseAligner
    aligner = PairwiseAligner()
    alignments = aligner.align(ref_seq, mut_seq)
    best_match = alignments[0]

    # print the visual match map showing | for matches and - or spaces for changes
    console.print("\n[bold]Alignment Map:[/bold]")
    console.print(str(best_match))

    # check exact base changes if lengths match
    if len(ref_seq) == len(mut_seq):
        for i in range(len(ref_seq)):
            if ref_seq[i] != mut_seq[i]:
                console.print(f"[yellow]Substitution at position {i+1}:[/yellow] {ref_seq[i]} -> {mut_seq[i]}")
    else:
        console.print(f"[yellow]Length difference detected (Insertion/Deletion):[/yellow] Ref={len(ref_seq)} bp vs Mut={len(mut_seq)} bp")

    # translate both to see if the mutation actually changes the protein
    ref_mrna = ref_seq.transcribe() if "T" in ref_seq else ref_seq
    mut_mrna = mut_seq.transcribe() if "T" in mut_seq else mut_seq

    ref_prot = str(ref_mrna.translate(to_stop=True))
    mut_prot = str(mut_mrna.translate(to_stop=True))

    console.print(f"\nHealthy Protein: [green]{ref_prot}[/green]")
    console.print(f"Mutated Protein: [red]{mut_prot}[/red]")

    if ref_prot == mut_prot:
        console.print("[bold green]Result: Silent Mutation (Final protein is unchanged)[/bold green]\n")
    else:
        console.print("[bold red]Result: Protein Altered! (Missense or Nonsense mutation)[/bold red]\n")

# --- FEATURE 1: BATCH PROCESSING FOR FILES OR ENTIRE FOLDERS ---
records_to_process = []

if args.sample:
    records_to_process.extend(list(SeqIO.parse(StringIO(sample), "fasta")))

elif args.input:
    # check if user gave a folder path
    if os.path.isdir(args.input):
        for filename in os.listdir(args.input):
            if filename.endswith((".fasta", ".fa", ".txt")):
                full_path = os.path.join(args.input, filename)
                records_to_process.extend(list(SeqIO.parse(full_path, "fasta")))
    # check if user gave a single file path
    elif os.path.isfile(args.input):
        records_to_process.extend(list(SeqIO.parse(args.input, "fasta")))
    else:
        console.print("[red]Error: Input file or folder not found.[/red]")

# if neither alignment nor batch input was provided, show help instructions
elif not (args.ref and args.mut):
    parser.print_help()

# process all collected sequences into one master table
if len(records_to_process) > 0:
    all_rows = []

    for rec in records_to_process:
        seq = rec.seq.upper()
        # calculate GC percentage using Biopython gc_fraction
        gc_pct = round(gc_fraction(seq) * 100, 2)

        mrna = seq.transcribe() if "T" in seq else seq
        chain = mrna.translate(to_stop=True)
        protein_str = str(chain)

        if len(protein_str) > 0:
            analysed = ProteinAnalysis(protein_str)
            weight = round(analysed.molecular_weight(), 2)
            point = round(analysed.isoelectric_point(), 2)
        else:
            weight, point = 0, 0

        all_rows.append({
            "Gene ID": rec.id,
            "Length (bp)": len(seq),
            "GC %": gc_pct,
            "Protein Length": len(protein_str),
            "Molecular Weight (Da)": weight,
            "pI": point,
            "Protein Chain": protein_str
        })

    # rank sequences by molecular weight from highest to lowest
    df = pd.DataFrame(all_rows).sort_values(by="Molecular Weight (Da)", ascending=False)

    # build master comparison table in terminal
    table = Table(title="Master Sequence Comparison (Ranked by Molecular Weight)")
    table.add_column("Gene ID", style="cyan")
    table.add_column("Length (bp)", justify="right")
    table.add_column("GC %", justify="right", style="magenta")
    table.add_column("Protein Len", justify="right")
    table.add_column("Weight (Da)", justify="right", style="green")
    table.add_column("Protein Chain", style="yellow")

    for _, r in df.iterrows():
        table.add_row(
            str(r["Gene ID"]),
            str(r["Length (bp)"]),
            f"{r['GC %']}%",
            str(r["Protein Length"]),
            str(r["Molecular Weight (Da)"]),
            str(r["Protein Chain"])
        )

    console.print("\n")
    console.print(table)

    # export files based on --export flag
    os.makedirs("output", exist_ok=True)

    if args.export in ["csv", "all"]:
        csv_path = os.path.join("output", "batch_report.csv")
        df.to_csv(csv_path, index=False)
        console.print(f"[green]Saved CSV report:[/green] {csv_path}")

    if args.export in ["png", "all"]:
        plt.figure(figsize=(8, 4))
        plt.bar(df["Gene ID"], df["Molecular Weight (Da)"], color="steelblue")
        plt.title("Molecular Weight Ranking")
        plt.xlabel("Gene ID")
        plt.ylabel("Molecular Weight (Da)")
        plt.tight_layout()
        png_path = os.path.join("output", "batch_chart.png")
        plt.savefig(png_path)
        plt.close()
        console.print(f"[green]Saved PNG chart:[/green] {png_path}\n")
