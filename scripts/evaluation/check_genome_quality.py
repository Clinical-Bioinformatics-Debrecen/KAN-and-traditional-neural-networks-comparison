
import csv
from statistics import mean, median

quality_file = "results/metrics/ecoli_selection_candidates.tsv"
ani_file = "results/metrics/ecoli_pairwise_summary.tsv"

# Genome quality
with open(quality_file) as f:
    genomes = list(csv.DictReader(f, delimiter="\t"))

completeness = [
    float(x["Completeness"])
    for x in genomes if x["Completeness"]
]

contamination = [
    float(x["Contamination"])
    for x in genomes if x["Contamination"]
]

contigs = [
    int(x["Number_of_contigs"])
    for x in genomes if x["Number_of_contigs"]
]

print("GENOME QUALITY")
print("-------------------------")
print("Genomes:", len(genomes))
print("Complete assemblies:", sum(
    x["Assembly_level"] == "Complete Genome" for x in genomes
))
print(f"Mean completeness: {mean(completeness):.2f}%")
print(f"Minimum completeness: {min(completeness):.2f}%")
print(f"Mean contamination: {mean(contamination):.2f}%")
print(f"Maximum contamination: {max(contamination):.2f}%")
print("Genomes with completeness >= 95%:",
      sum(x >= 95 for x in completeness))
print("Genomes with contamination <= 2%:",
      sum(x <= 2 for x in contamination))
print("Genomes with one contig:", sum(x == 1 for x in contigs))

# ANI coverage
with open(ani_file) as f:
    pairs = list(csv.DictReader(f, delimiter="\t"))

coverage = [
    float(x["min_coverage"])
    for x in pairs if x["min_coverage"]
]

print("\nANI COVERAGE")
print("-------------------------")
print("Genome pairs:", len(coverage))
print(f"Mean coverage: {mean(coverage):.2f}%")
print(f"Median coverage: {median(coverage):.2f}%")
print(f"Minimum coverage: {min(coverage):.2f}%")

for threshold in [50, 80, 95]:
    print(
        f"Pairs with coverage >= {threshold}%:",
        sum(x >= threshold for x in coverage)
    )
