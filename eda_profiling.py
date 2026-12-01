import os
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

# 1. Configure input and output directories
DATA_DIR = "data"
INPUT_FILE = os.path.join(DATA_DIR, "data_mutations.txt")
FILTERED_CSV_PATH = os.path.join(DATA_DIR, "filtered_brca_mutations.csv")
PLOT1_PATH = os.path.join(DATA_DIR, "brca_mutation_counts.png")
PLOT2_PATH = os.path.join(DATA_DIR, "variant_classification.png")

os.makedirs(DATA_DIR, exist_ok=True)

print("=" * 60)
print("Loading TCGA Breast Invasive Carcinoma Dataset...")
print("=" * 60)

# 2. Load essential somatic variant columns from MAF file
columns_to_load = [
    "Hugo_Symbol",
    "Variant_Classification",
    "Variant_Type",
    "Tumor_Seq_Allele2",
    "HGVSp_Short",
    "Tumor_Sample_Barcode",
]

df = pd.read_csv(
    INPUT_FILE,
    sep="\t",
    comment="#",
    low_memory=False,
    usecols=columns_to_load,
)

print(f"Total somatic mutations across all genes: {len(df):,}")
print(f"Total unique patient samples: {df['Tumor_Sample_Barcode'].nunique():,}")

# 3. Filter for BRCA1 and BRCA2 somatic variants
brca_df = df[df["Hugo_Symbol"].isin(["BRCA1", "BRCA2"])].copy()

print("\n" + "=" * 60)
print("BRCA1 & BRCA2 MUTATION OVERVIEW")
print("=" * 60)
print(f"Total BRCA mutations: {len(brca_df)}")
print(brca_df["Hugo_Symbol"].value_counts())

# 4. Summarize variant classifications across BRCA1 and BRCA2
print("\n" + "=" * 60)
print("VARIANT CLASSIFICATION SUMMARY")
print("=" * 60)
classification_summary = (
    brca_df.groupby(["Hugo_Symbol", "Variant_Classification"])
    .size()
    .unstack(fill_value=0)
)
print(classification_summary)

# 5. Identify top recurrent protein changes (hotspots)
print("\n" + "=" * 60)
print("TOP PROTEIN MUTATIONS (HGVSp_Short)")
print("=" * 60)
print(brca_df["HGVSp_Short"].value_counts().head(10))

# 6. Export filtered BRCA1/BRCA2 variants for downstream analysis
brca_df.to_csv(FILTERED_CSV_PATH, index=False)
print(f"\nFiltered BRCA data successfully saved to: {FILTERED_CSV_PATH}")

# 7. Generate exploratory data analysis (EDA) visualizations
print("\n" + "=" * 60)
print("GENERATING VISUALIZATIONS...")
print("=" * 60)

plt.figure(figsize=(8, 5))
sns.countplot(data=brca_df, x="Hugo_Symbol", palette="Set2")
plt.title("Total Somatic Mutations: BRCA1 vs BRCA2")
plt.xlabel("Gene")
plt.ylabel("Mutation Count")
plt.savefig(PLOT1_PATH, dpi=300, bbox_inches="tight")
plt.close()

plt.figure(figsize=(10, 6))
sns.countplot(
    data=brca_df, y="Variant_Classification", hue="Hugo_Symbol", palette="viridis"
)
plt.title("Variant Classification in BRCA1 & BRCA2")
plt.xlabel("Mutation Count")
plt.ylabel("Mutation Type")
plt.legend(title="Gene")
plt.savefig(PLOT2_PATH, dpi=300, bbox_inches="tight")
plt.close()

print(f"Visualizations successfully saved to '{DATA_DIR}/'!")
print("=" * 60)
