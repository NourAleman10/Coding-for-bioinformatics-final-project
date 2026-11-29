import pandas as pd

# Read S1: column names are in the second row.
data = pd.read_excel("data/raw/Supplementary Table S1.xlsx", header=1)

# Identify the nine sample intensity columns.
intensity_cols = [
    f"Intensity {group}_{rep}"
    for group in ["LB", "LH", "ST"]
    for rep in [1, 2, 3]
]

# Check that the required columns exist.
required = ["Peptide"] + intensity_cols
missing = [col for col in required if col not in data.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

# Check for missing sequences and invalid intensities.
if data["Peptide"].isna().any():
    raise ValueError("Some peptide sequences are missing.")

intensities = data[intensity_cols].apply(pd.to_numeric, errors="raise")

if intensities.isna().any().any() or (intensities < 0).any().any():
    raise ValueError("Intensities contain missing or negative values.")

data[intensity_cols] = intensities

# Combine peptide forms that share the same sequence.
peptides = data.groupby("Peptide", as_index=False)[intensity_cols].sum()

# Calculate the length of each peptide sequence.
peptides["length"] = peptides["Peptide"].str.len()

# Save the prepared table for R.
peptides.to_csv("data/processed/peptides.csv", index=False)

print("Original rows:", len(data))
print("Unique peptide sequences:", len(peptides))
print("Saved: data/processed/peptides.csv")
# ChatGPT helped draft and explain this script; I ran it and checked its output.
