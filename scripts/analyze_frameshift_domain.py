from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib_venn import venn2
from matplotlib.patches import Patch

# ==========================================
# 1. SET UP FOLDER PATHS
# ==========================================

BASE_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = BASE_DIR / "data"
FIGURE_DIR = BASE_DIR / "figures"
RESULTS_DIR = BASE_DIR / "results"

FIGURE_DIR.mkdir(exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)

plt.close("all")

# ==========================================
# 2. LOAD INTERPROSCAN DATA
# ==========================================

columns = [
    "Protein_ID",
    "MD5",
    "Protein_Length",
    "Analysis",
    "Signature_ID",
    "Signature_Description",
    "Start",
    "End",
    "Score",
    "Status",
    "Date",
    "InterPro_ID",
    "InterPro_Name",
    "GO_Terms",
    "Pathways"
]

batches = []

for i in range(1, 4):

    batch = pd.read_csv(
        DATA_DIR / f"interproscan_batch_{i}.tsv",
        sep="\t",
        header=None,
        names=columns
    )

    batch["Batch"] = i
    batches.append(batch)

# Combine all three batches
data = pd.concat(batches, ignore_index=True)

# Keep only valid InterPro IDs
data = data[
    data["InterPro_ID"].str.fullmatch(
        r"IPR\d+", na=False
    )
].copy()

# Extract transcript information
data["Transcript"] = (
    data["Protein_ID"].str.split("|").str[1]
)

# Extract frameshift type
data["Frame"] = (
    data["Protein_ID"].str.split("|").str[2]
)

# Remove repeated annotations within the same protein
unique_matches = data.drop_duplicates(
    subset=["Protein_ID", "InterPro_ID"]
)

print("\n===== DATASET SUMMARY =====")

print("Total annotation records:", len(data))

print(
    "Proteins with valid InterPro entries:",
    data["Protein_ID"].nunique()
)

print(
    "Unique InterPro entries:",
    data["InterPro_ID"].nunique()
)

print(
    "Unique protein-entry associations:",
    len(unique_matches)
)

# ==========================================
# 3. HELPER FUNCTION FOR SAVING GRAPHS
# ==========================================

def save_figure(fig, filename):

    output_path = FIGURE_DIR / filename

    fig.tight_layout()

    fig.savefig(
        output_path,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    print("\nGraph saved:", output_path)

    # Display the graph
    plt.show()

    plt.close(fig)


# ==========================================
# QUESTION 1:
# WHAT ARE THE UNIQUE INTERPRO DOMAINS?
# ==========================================

domain_summary = (
    data.groupby("InterPro_ID")
    .agg(
        InterPro_Name=("InterPro_Name", "first"),
        Protein_Count=("Protein_ID", "nunique"),
        Batch_Count=("Batch", "nunique"),
        Frameshift_Types=(
            "Frame",
            lambda x: ", ".join(
                sorted(x.dropna().unique())
            )
        )
    )
    .reset_index()
    .sort_values(
        ["Protein_Count", "InterPro_ID"],
        ascending=[False, True]
    )
)

print("\n===== UNIQUE INTERPRO ENTRIES =====")

print(domain_summary.to_string(index=False))

# Save results
domain_summary.to_csv(
    RESULTS_DIR / "unique_interpro_domains.csv",
    index=False
)

# ==========================================
# GRAPH 1: ALL UNIQUE INTERPRO ENTRIES
# ==========================================

fig, ax = plt.subplots(figsize=(14, 11))

colors = [
    "steelblue" if count > 1 else "lightgray"
    for count in domain_summary["Protein_Count"]
]

labels = (
    domain_summary["InterPro_Name"].fillna("Unknown")
    + " (" + domain_summary["InterPro_ID"] + ")"
)

bars = ax.barh(
    labels,
    domain_summary["Protein_Count"],
    color=colors,
    edgecolor="black"
)

ax.bar_label(bars, padding=4)

ax.invert_yaxis()

ax.set_xlabel("Number of Unique Proteins")
ax.set_ylabel("InterPro Entry")

ax.set_title(
    "Unique InterPro Entries in Frameshift Proteins"
)

max_count = int(domain_summary["Protein_Count"].max())

ax.set_xticks(range(max_count + 1))
ax.set_xlim(0, max_count + 0.5)

legend_elements = [
    Patch(
        facecolor="steelblue",
        edgecolor="black",
        label="Recurring entries"
    ),
    Patch(
        facecolor="lightgray",
        edgecolor="black",
        label="Entries appearing once"
    )
]

ax.legend(handles=legend_elements, loc="lower right")

save_figure(
    fig,
    "all_unique_domains.png"
)

# ==========================================
# QUESTION 2:
# DO INTERPRO ENTRIES RECUR ACROSS BATCHES?
# ==========================================

seen_ids = set()
batch_results = []

# Number of submitted protein candidates
candidate_counts = [100, 200, 234]

for i in range(1, 4):

    batch_data = data[data["Batch"] == i]

    batch_ids = set(batch_data["InterPro_ID"])

    new_ids = batch_ids - seen_ids

    repeated_ids = batch_ids & seen_ids

    seen_ids.update(batch_ids)

    batch_results.append({
        "Batch": i,
        "Cumulative_Candidates": candidate_counts[i - 1],
        "Unique_Entries": len(batch_ids),
        "New_Entries": len(new_ids),
        "Repeated_Entries": len(repeated_ids),
        "Cumulative_Entries": len(seen_ids)
    })

batch_summary = pd.DataFrame(batch_results)

print("\n===== INTERPRO ENTRIES ACROSS BATCHES =====")

print(batch_summary.to_string(index=False))

batch_summary.to_csv(
    RESULTS_DIR / "interpro_batch_summary.csv",
    index=False
)

# Identify entries appearing in multiple batches
shared_batch_domains = domain_summary[
    domain_summary["Batch_Count"] > 1
]

print("\nEntries Appearing Across Multiple Batches:")

print(shared_batch_domains.to_string(index=False))

shared_batch_domains.to_csv(
    RESULTS_DIR / "shared_batch_domains.csv",
    index=False
)

# ==========================================
# GRAPH 2: CUMULATIVE INTERPRO DISCOVERY
# ==========================================

fig, ax = plt.subplots(figsize=(9, 6))

ax.plot(
    batch_summary["Cumulative_Candidates"],
    batch_summary["Cumulative_Entries"],
    marker="o",
    markersize=9,
    linewidth=2,
    color="steelblue"
)

for x, y in zip(
    batch_summary["Cumulative_Candidates"],
    batch_summary["Cumulative_Entries"]
):

    ax.annotate(
        str(y),
        (x, y),
        xytext=(0, 10),
        textcoords="offset points",
        ha="center",
        fontsize=12
    )

ax.set_xlabel("Number of Protein Candidates")

ax.set_ylabel(
    "Cumulative Unique InterPro Entries"
)

ax.set_title(
    "Cumulative InterPro Entry Discovery"
)

ax.set_xticks(candidate_counts)

ax.set_ylim(
    0,
    batch_summary["Cumulative_Entries"].max() + 5
)

ax.grid(alpha=0.3)

save_figure(
    fig,
    "cumulative_domain_discovery.png"
)

# ==========================================
# GRAPH 3: NEW AND REPEATED ENTRIES
# ACROSS BATCHES
# ==========================================

fig, ax = plt.subplots(figsize=(9, 6))

batch_labels = [
    f"Batch {i}"
    for i in batch_summary["Batch"]
]

new_bars = ax.bar(
    batch_labels,
    batch_summary["New_Entries"],
    color="steelblue",
    label="New entries"
)

repeated_bars = ax.bar(
    batch_labels,
    batch_summary["Repeated_Entries"],
    bottom=batch_summary["New_Entries"],
    color="orange",
    label="Previously identified entries"
)

ax.bar_label(
    new_bars,
    label_type="center",
    color="white"
)

repeated_labels = [
    str(count) if count > 0 else ""
    for count in batch_summary["Repeated_Entries"]
]

ax.bar_label(
    repeated_bars,
    labels=repeated_labels,
    label_type="center"
)

ax.set_xlabel("InterProScan Batch")

ax.set_ylabel("Number of Unique InterPro Entries")

ax.set_title(
    "New and Repeated InterPro Entries Across Batches"
)

ax.legend()

ax.set_ylim(
    0,
    batch_summary["Unique_Entries"].max() + 2
)

save_figure(
    fig,
    "interpro_entries_across_batches.png"
)

# ==========================================
# QUESTION 3:
# ARE THERE RECURRING INTERPRO DOMAINS?
# ==========================================

recurring_domains = domain_summary[
    domain_summary["Protein_Count"] > 1
].copy()

print("\n===== RECURRING INTERPRO ENTRIES =====")

print(
    "Number of recurring entries:",
    len(recurring_domains)
)

print(recurring_domains.to_string(index=False))

recurring_domains.to_csv(
    RESULTS_DIR / "recurring_domains.csv",
    index=False
)

# ==========================================
# GRAPH 4: RECURRING INTERPRO ENTRIES
# ==========================================

if not recurring_domains.empty:

    fig, ax = plt.subplots(figsize=(11, 5))

    labels = (
        recurring_domains["InterPro_Name"]
        + " (" + recurring_domains["InterPro_ID"] + ")"
    )

    bars = ax.barh(
        labels,
        recurring_domains["Protein_Count"],
        color="steelblue",
        edgecolor="black"
    )

    ax.bar_label(bars, padding=4)

    ax.invert_yaxis()

    ax.set_xlabel("Number of Unique Proteins")
    ax.set_ylabel("InterPro Entry")

    ax.set_title(
        "Recurring InterPro Entries in Frameshift Proteins"
    )

    max_count = int(
        recurring_domains["Protein_Count"].max()
    )

    ax.set_xticks(range(max_count + 1))
    ax.set_xlim(0, max_count + 0.5)

    save_figure(
        fig,
        "recurring_domains.png"
    )

# ==========================================
# COMPARE +1 AND +2 FRAMESHIFT TYPES
# ==========================================

plus1 = data[
    data["Frame"].isin(["+1", "1"])
]

plus2 = data[
    data["Frame"].isin(["+2", "2"])
]

plus1_ids = set(plus1["InterPro_ID"])
plus2_ids = set(plus2["InterPro_ID"])

# Entries exclusive to each frameshift type
plus1_only = plus1_ids - plus2_ids
plus2_only = plus2_ids - plus1_ids

# Entries shared between both frameshift types
shared_ids = plus1_ids & plus2_ids

print("\n===== FRAMESHIFT TYPE COMPARISON =====")

print("+1 exclusive entries:", len(plus1_only))

print("+2 exclusive entries:", len(plus2_only))

print("Shared entries:", len(shared_ids))

shared_domains = domain_summary[
    domain_summary["InterPro_ID"].isin(shared_ids)
]

print("\nShared InterPro Entries:")

print(shared_domains.to_string(index=False))

shared_domains.to_csv(
    RESULTS_DIR / "shared_frameshift_domains.csv",
    index=False
)

# ==========================================
# GRAPH 5: FRAMESHIFT TYPE OVERLAP
# ==========================================

if plus1_ids or plus2_ids:

    fig, ax = plt.subplots(figsize=(8, 6))

    venn2(
        subsets=(
            len(plus1_only),
            len(plus2_only),
            len(shared_ids)
        ),
        set_labels=(
            "+1 Frameshift",
            "+2 Frameshift"
        ),
        set_colors=(
            "steelblue",
            "orange"
        ),
        alpha=0.5,
        ax=ax
    )

    ax.set_title(
        "InterPro Entry Overlap Between Frameshift Types"
    )

    save_figure(
        fig,
        "frameshift_overlap.png"
    )

else:

    print("Check frameshift labels in Protein_ID.")

# ==========================================
# FINAL SUMMARY
# ==========================================

print("\n===== FINAL RESEARCH SUMMARY =====")

print("Total protein candidates analyzed: 234")

print("Total annotation records:", len(data))

print(
    "Proteins with valid InterPro entries:",
    data["Protein_ID"].nunique()
)

print(
    "Unique InterPro entries:",
    len(domain_summary)
)

print(
    "Recurring InterPro entries:",
    len(recurring_domains)
)

print(
    "Entries appearing across multiple batches:",
    len(shared_batch_domains)
)

print(
    "Entries shared between +1 and +2 frameshifts:",
    len(shared_ids)
)

print("\nAll results saved in:", RESULTS_DIR)

print("All graphs saved in:", FIGURE_DIR)

print("\nAnalysis completed successfully.")