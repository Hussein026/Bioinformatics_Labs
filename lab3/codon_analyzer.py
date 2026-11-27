"""
Lab 3 - Codon Frequency Analyzer
Reads a FASTA genome, slides a window of 3 over the sequence,
counts every codon, shows top 10 with amino acids,
then asks Claude AI for food sources.

Usage: python codon_analyzer.py genome.fasta
Requires: pip install matplotlib
"""
import sys
import gzip
import json
import urllib.request
from collections import Counter

CODON_TABLE = {
    "UUU": "Phenylalanine", "UUC": "Phenylalanine", "UUA": "Leucine",   "UUG": "Leucine",
    "CUU": "Leucine",       "CUC": "Leucine",       "CUA": "Leucine",   "CUG": "Leucine",
    "AUU": "Isoleucine",    "AUC": "Isoleucine",    "AUA": "Isoleucine","AUG": "Methionine",
    "GUU": "Valine",        "GUC": "Valine",        "GUA": "Valine",    "GUG": "Valine",
    "UCU": "Serine",        "UCC": "Serine",        "UCA": "Serine",    "UCG": "Serine",
    "CCU": "Proline",       "CCC": "Proline",       "CCA": "Proline",   "CCG": "Proline",
    "ACU": "Threonine",     "ACC": "Threonine",     "ACA": "Threonine", "ACG": "Threonine",
    "GCU": "Alanine",       "GCC": "Alanine",       "GCA": "Alanine",   "GCG": "Alanine",
    "UAU": "Tyrosine",      "UAC": "Tyrosine",      "UAA": "STOP",      "UAG": "STOP",
    "CAU": "Histidine",     "CAC": "Histidine",     "CAA": "Glutamine", "CAG": "Glutamine",
    "AAU": "Asparagine",    "AAC": "Asparagine",    "AAA": "Lysine",    "AAG": "Lysine",
    "GAU": "Aspartic acid", "GAC": "Aspartic acid", "GAA": "Glutamic acid","GAG": "Glutamic acid",
    "UGU": "Cysteine",      "UGC": "Cysteine",      "UGA": "STOP",      "UGG": "Tryptophan",
    "CGU": "Arginine",      "CGC": "Arginine",      "CGA": "Arginine",  "CGG": "Arginine",
    "AGU": "Serine",        "AGC": "Serine",        "AGA": "Arginine",  "AGG": "Arginine",
    "GGU": "Glycine",       "GGC": "Glycine",       "GGA": "Glycine",   "GGG": "Glycine",
}


def read_fasta(path):
    """Return the genome sequence (uppercase) from a FASTA file."""
    seq = []
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as f:
        for line in f:
            line = line.strip()
            if line.startswith(">") or not line:
                continue
            seq.append(line.upper())
    return "".join(seq)


def count_codons(seq):
    """Slide a window of 3 positions (step 1) and count each codon."""
    counts = Counter()
    for i in range(len(seq) - 2):
        codon = seq[i:i + 3]
        if set(codon) <= set("ACGT"):
            counts[codon] += 1
    return counts


def ask_ai(amino_acids):
    """Ask Claude AI what foods contain these amino acids."""
    aa_list = ", ".join(amino_acids)
    prompt = (
        f"I analyzed the SARS-CoV-2 genome and found these top amino acids "
        f"from the most frequent codons: {aa_list}. "
        f"For each amino acid, give me the top 3 food sources that contain it. "
        f"Reply with one line per amino acid in this exact format: "
        f"AminoAcid: food1, food2, food3"
    )

    payload = json.dumps({
        "model": "claude-haiku-5-5",
        "max_tokens": 600,
        "messages": [{"role": "user", "content": prompt}]
    }).encode()

    req = urllib.request.Request(
        "https://api.anthropic.com/v1/messages",
        data=payload,
        headers={"Content-Type": "application/json"},
        method="POST"
    )

    try:
        with urllib.request.urlopen(req, timeout=15) as resp:
            data = json.loads(resp.read())
            return data["content"][0]["text"]
    except Exception as e:
        return f"AI call failed: {e}"


def show_chart(top10):
    """Bar chart of the top 10 codons (opens a window and saves a PNG)."""
    import matplotlib.pyplot as plt

    labels = [f"{c}\n{CODON_TABLE[c.replace('T', 'U')]}" for c, _ in top10]
    values = [n for _, n in top10]
    plt.figure(figsize=(12, 6))
    bars = plt.bar(labels, values, color="steelblue")
    plt.bar_label(bars)
    plt.title("Top 10 codons in the genome")
    plt.xlabel("Codon (amino acid)")
    plt.ylabel("Count")
    plt.xticks(fontsize=8)
    plt.tight_layout()
    plt.savefig("top10_codons.png", dpi=150)
    plt.show()


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "GCF_009858895.2_ASM985889v3_genomic.fna"
    seq = read_fasta(path)
    counts = count_codons(seq)
    total = sum(counts.values())

    print(f"Genome length: {len(seq)} bases")
    print(f"Total codons counted: {total}\n")
    print(f"{'Rank':<5}{'DNA':<6}{'RNA':<6}{'Count':<9}{'Freq %':<9}Amino acid")
    print("-" * 50)

    top10 = counts.most_common(10)
    amino_acids = []
    seen = set()
    for rank, (codon, n) in enumerate(top10, 1):
        rna = codon.replace("T", "U")
        aa  = CODON_TABLE[rna]
        print(f"{rank:<5}{codon:<6}{rna:<6}{n:<9}{n / total * 100:<9.2f}{aa}")
        if aa != "STOP" and aa not in seen:
            amino_acids.append(aa)
            seen.add(aa)

    print("\n" + "=" * 55)
    print("AI AGENT - Foods for the top 10 amino acids:")
    print("=" * 55)
    print(ask_ai(amino_acids))

    show_chart(top10)


if __name__ == "__main__":
    main()