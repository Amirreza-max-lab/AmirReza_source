# AmirReza_source
Python-based analysis and visualization of Oxford Nanopore Technologies (ONT) sequencing data, developed as part of a Python for Life Sciences course at the University of Bonn.  اگ
# 1. Load the raw ONT sequencing data
# The file contains one header line followed by sequencing records.
# Change this path if the file is stored somewhere else on your computer.

from pathlib import Path

DATA_PATH = Path("C:\py.proj\MinION_doc_red - Copy.txt")

with open(DATA_PATH, "r", encoding="utf-8") as f:
    header = f.readline().strip().split()
    raw_lines = f.readlines()

print("Raw records:", len(raw_lines))
print("Header:", header)
# 2. Helper functions used throughout the analysis
# min() and max() are built-in Python functions, so they are used directly later.
# The custom functions below are only used for calculations that are not built in,
# or to safely handle missing values.

import math

MISSING_VALUES = {"", "n/a", "N/A", "NA", "na", "NaN", "nan", "None", "none", "-"}

SKIP_WORDS = ["DNA", "DRS", "FRX", "FRX2", "FRX3", "FRX4", "PoreC", "RESTART", "neugestartet", "DataLite", "DaLit", "beads", "run", "Run"]

# These corrections make abbreviated plant names more complete in the output tables and figures.
# They can be extended if more incomplete names are found in the dataset.

SPECIES_NAME_CORRECTIONS = {"thaliana": "Arabidopsis thaliana", "gibba": "Utricularia gibba", "vulgaris white": "Beta vulgaris white", "vulgaris": "Beta vulgaris", "avellana": "Corylus avellana"}

def safe_float(value):
    """Convert a value to float. Return None for n/a or non-numeric values."""
    if value in MISSING_VALUES:
        return None
    try:
        return float(value)
    except ValueError:
        return None

def valid_number(value):
    """Return True only for positive numerical sequencing metrics."""
    return value is not None and value > 0

def get_valid_values(records, metric):
    """Extract positive numerical values for one metric from a list of records."""
    values = []
    for record in records:
        value = record[metric]
        if valid_number(value):
            values.append(value)
    return values

def calculate_mean(values):
    if len(values) == 0:
        return None
    return sum(values) / len(values)

def calculate_median(values):
    if len(values) == 0:
        return None
    sorted_values = sorted(values)
    n = len(sorted_values)
    if n % 2 == 1:
        return sorted_values[n // 2]
    return (sorted_values[n // 2 - 1] + sorted_values[n // 2]) / 2

def calculate_standard_deviation(values):
    """Calculate sample standard deviation. Return 0 for one value and None for no values."""
    if len(values) == 0:
        return None
    if len(values) == 1:
        return 0
    mean_value = calculate_mean(values)
    squared_differences = []
    for value in values:
        squared_differences.append((value - mean_value) ** 2)
    return math.sqrt(sum(squared_differences) / (len(values) - 1))

def format_number(value, digits=2):
    """Format numbers for cleaner printed output."""
    if value is None:
        return "n/a"
    return round(value, digits)

def get_plant_name(run_name):
    """Extract an approximate plant name from the Run field."""
    text = run_name.replace("-", "_")
    parts = text.split("_")
    plant_words = []

    for word in parts:
        if word.startswith("R") and len(word) >= 4 and word[1:4].isdigit():
            continue
        if word in SKIP_WORDS:
            continue
        if len(word) <= 1:
            continue
        if word.isdigit():
            continue
        if word.isupper() and len(word) <= 3:
            continue
        plant_words.append(word)

    if len(plant_words) >= 2:
        plant_name = plant_words[0] + " " + plant_words[1]
    elif len(plant_words) == 1:
        plant_name = plant_words[0]
    else:
        plant_name = run_name

    if "thaliana" in plant_name:
        plant_name = "Arabidopsis thaliana"
    elif "gibba" in plant_name:
        plant_name = "Utricularia gibba"
    elif "vulgaris white" in plant_name:
        plant_name = "Beta vulgaris white"
    elif plant_name in SPECIES_NAME_CORRECTIONS:
        plant_name = SPECIES_NAME_CORRECTIONS[plant_name]

    return plant_name

print("Helper functions are ready.")
# 3. Parse and clean the data more safely
# Important change compared with the previous version:
# The first three tokens after the flow cell type are treated as Output, Read N50,
# and Number of Reads. Non-numeric values are stored as None instead of being skipped.
# This prevents a later numeric column from accidentally shifting into the wrong metric.

all_records = []
removed_lines = []

for line in raw_lines:
    tokens = line.strip().split()
    flow_index = -1

    for i in range(len(tokens)):
        if tokens[i] == "R9.4.1" or tokens[i] == "R10.4.1":
            flow_index = i

    if flow_index == -1:
        removed_lines.append({"reason": "FlowCellType not found", "line": line})
        continue

    if len(tokens) <= flow_index + 3:
        removed_lines.append({"reason": "Fewer than three metric tokens after FlowCellType", "line": line})
        continue

    run_name = tokens[0]
    sample = tokens[1]
    flow_cell_type = tokens[flow_index]
    flow_cell = tokens[flow_index - 1]

    if flow_index >= 4:
        unique_id = tokens[flow_index - 2]
    else:
        unique_id = ""

    output = safe_float(tokens[flow_index + 1])
    read_n50 = safe_float(tokens[flow_index + 2])
    number_of_reads = safe_float(tokens[flow_index + 3])

    record = {"Run": run_name, "Sample": sample, "UniqueID": unique_id, "FlowCell": flow_cell, "FlowCellType": flow_cell_type, "Output": output, "ReadN50": read_n50, "NumberOfReads": number_of_reads, "PlantName": get_plant_name(run_name)}

    all_records.append(record)

# full_analysis_data contains records where all three key metrics are positive.
# Metric-specific analyses below can still use records with only one valid metric.
full_analysis_data = []
for record in all_records:
    if valid_number(record["Output"]) and valid_number(record["ReadN50"]) and valid_number(record["NumberOfReads"]):
        full_analysis_data.append(record)

print("Parsed records:", len(all_records))
print("Removed lines during parsing:", len(removed_lines))
print("Records with all three valid metrics:", len(full_analysis_data))
print("Records with valid Output:", len(get_valid_values(all_records, "Output")))
print("Records with valid Read N50:", len(get_valid_values(all_records, "ReadN50")))
print("Records with valid Number of Reads:", len(get_valid_values(all_records, "NumberOfReads")))

print("\nFirst parsed record:")
print(all_records[0])
# 4. Check whether high-output runs are present
# This directly addresses the feedback that runs with >10 Gbp might be missing.

high_output_runs = []

for record in all_records:
    if valid_number(record["Output"]) and record["Output"] > 10:
        high_output_runs.append(record)

print("Runs with Output > 10 Gbp:", len(high_output_runs))
print("Run\tSample\tPlant\tFlowCellType\tOutput\tReadN50\tNumberOfReads")

for record in high_output_runs:
    print(record["Run"], "\t", record["Sample"], "\t", record["PlantName"], "\t", record["FlowCellType"], "\t", record["Output"], "\t", record["ReadN50"], "\t", record["NumberOfReads"])
    
print("\nNote:")
print("High-output runs are present in the cleaned dataset.")
print("Top samples are ranked by mean Output per sample, not by maximum Output of a single run.")
print("Therefore, a sample with one very high-output run may not always appear at the top if its average Output is lower.")
# 5. Overall descriptive statistics
# Standard deviation is included whenever the mean is shown.

outputs = get_valid_values(all_records, "Output")
n50_values = get_valid_values(all_records, "ReadN50")
read_numbers = get_valid_values(all_records, "NumberOfReads")

print("Overall Statistics")
print("Metric\tN\tMean\tSD\tMin\tMedian\tMax")

metrics = [["Output (Gbp)", outputs, 2], ["Read N50 (bp)", n50_values, 0], ["Number of Reads", read_numbers, 0]]

for item in metrics:
    metric_name = item[0]
    values = item[1]
    digits = item[2]
    print(metric_name, "\t", len(values), "\t", format_number(calculate_mean(values), digits), "\t", format_number(calculate_standard_deviation(values), digits), "\t", format_number(min(values), digits), "\t", format_number(calculate_median(values), digits), "\t", format_number(max(values), digits))
# 6. Group records by flow cell chemistry
# Means, medians, and standard deviations are calculated for each metric.

flowcell_groups = {}

for record in all_records:
    flow_type = record["FlowCellType"].strip()
    if flow_type not in flowcell_groups:
        flowcell_groups[flow_type] = []
    flowcell_groups[flow_type].append(record)

print("FlowCellType comparison")
print("FlowCellType\tRuns\tMean Output\tSD Output\tMedian Output\tMean Read N50\tSD Read N50\tMean Reads\tSD Reads")

for flow_type in flowcell_groups:
    records = flowcell_groups[flow_type]
    output_values = get_valid_values(records, "Output")
    n50_values_group = get_valid_values(records, "ReadN50")
    read_values = get_valid_values(records, "NumberOfReads")

    print(flow_type, "\t", len(output_values), "\t", format_number(calculate_mean(output_values), 2), "\t", format_number(calculate_standard_deviation(output_values), 2), "\t", format_number(calculate_median(output_values), 2), "\t", format_number(calculate_mean(n50_values_group), 0), "\t", format_number(calculate_standard_deviation(n50_values_group), 0), "\t", format_number(calculate_mean(read_values), 0), "\t", format_number(calculate_standard_deviation(read_values), 0))

# 7. Group records by sample and calculate sample-level statistics
# Standard deviation is included to show variation around the mean.
# Top samples are ranked by mean Output using all records with valid Output.

sample_groups = {}

for record in all_records:
    sample = record["Sample"]
    if sample not in sample_groups:
        sample_groups[sample] = []
    sample_groups[sample].append(record)

sample_summary = []

for sample in sample_groups:
    records = sample_groups[sample]
    sample_outputs = get_valid_values(records, "Output")
    sample_n50 = get_valid_values(records, "ReadN50")
    sample_reads = get_valid_values(records, "NumberOfReads")
    plant_name = records[0]["PlantName"]

    if len(sample_outputs) == 0:
        continue

    valid_run_count = len(sample_outputs)
    mean_output = calculate_mean(sample_outputs)
    median_output = calculate_median(sample_outputs)
    sd_output = calculate_standard_deviation(sample_outputs)
    max_output = max(sample_outputs)

    mean_n50 = calculate_mean(sample_n50)
    median_n50 = calculate_median(sample_n50)
    sd_n50 = calculate_standard_deviation(sample_n50)

    mean_reads = calculate_mean(sample_reads)
    median_reads = calculate_median(sample_reads)
    sd_reads = calculate_standard_deviation(sample_reads)

    sample_summary.append([sample, plant_name, valid_run_count, mean_output, median_output, mean_n50, median_n50, mean_reads, median_reads, sd_output, sd_n50, sd_reads, max_output])

sample_summary = sorted(sample_summary, key=lambda x: x[3], reverse=True)
sample_comparison = sample_summary

print("Top 10 Samples by Mean Output")
print("Sample\tPlant\tRuns\tMean Output\tSD Output\tMedian Output\tMax Output\tMean Read N50\tSD Read N50\tMean Reads")

for item in sample_summary[:10]:
    print(item[0], "\t", item[1], "\t", item[2], "\t", format_number(item[3], 2), "\t", format_number(item[9], 2), "\t", format_number(item[4], 2), "\t", format_number(item[12], 2), "\t", format_number(item[5], 0), "\t", format_number(item[10], 0), "\t", format_number(item[7], 0))

# 8. Bar plot: top samples by mean Output
# Error bars show the standard deviation of Output for each sample.

import matplotlib.pyplot as plt

top_n = 10
top_samples = sample_summary[:top_n]

x_labels = []
mean_outputs = []
std_outputs = []

for item in top_samples:
    sample = item[0]
    plant = item[1]
    label = sample + "\n" + plant
    x_labels.append(label)
    mean_outputs.append(item[3])
    std_outputs.append(item[9] if item[9] is not None else 0)

plt.figure(figsize=(13, 7))
plt.bar(x_labels, mean_outputs, yerr=std_outputs, capsize=5, color="blue", edgecolor="black")

for i in range(len(x_labels)):
    plt.text(i, mean_outputs[i] + 0.1, str(round(mean_outputs[i], 2)), ha="center", fontsize=8)

plt.xlabel("Sample / Plant")
plt.ylabel("Mean Output (Gbp)")
plt.title("Top 10 Samples by Mean Output with Standard Deviation")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.show()

# 9. Bar plot: top samples by mean Read N50
# The top samples are ranked by mean Read N50, not by Output.
# Error bars show the standard deviation of Read N50.

top_n = 10
sample_summary_by_n50 = sorted([item for item in sample_summary if item[5] is not None], key=lambda x: x[5], reverse=True)
top_samples_n50 = sample_summary_by_n50[:top_n]

x_labels = []
mean_n50_values = []
std_n50_values = []

for item in top_samples_n50:
    sample = item[0]
    plant = item[1]
    label = sample + "\n" + plant
    x_labels.append(label)
    mean_n50_values.append(item[5])
    std_n50_values.append(item[10] if item[10] is not None else 0)

plt.figure(figsize=(13, 7))
plt.bar(x_labels, mean_n50_values, yerr=std_n50_values, capsize=5, color="red", edgecolor="black")

for i in range(len(x_labels)):
    plt.text(i, mean_n50_values[i] + 300, str(round(mean_n50_values[i], 0)), ha="center", fontsize=8)

plt.xlabel("Sample / Plant")
plt.ylabel("Mean Read N50 (bp)")
plt.title("Top 10 Samples by Mean Read N50 with Standard Deviation")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.show()

# 10. Scatter plot: mean Output versus mean Read N50
# This plot checks whether high-output samples also produce longer reads.

top_samples = sample_summary[:10]

plt.figure(figsize=(12, 7))

for item in top_samples:
    sample = item[0]
    plant = item[1]
    mean_output = item[3]
    mean_n50 = item[5]

    if mean_output is not None and mean_n50 is not None:
        plt.scatter(mean_output, mean_n50, s=60)
        label = sample + "\n" + plant
        plt.text(mean_output + 0.05, mean_n50 + 200, label, fontsize=8)

plt.xlabel("Mean Output (Gbp)")
plt.ylabel("Mean Read N50 (bp)")
plt.title("Top 10 Samples: Mean Output vs Mean Read N50")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.show()

# 11. Sample-based boxplot of Output
# This shows variation and outliers within each top sample.
# Individual run-level points are shown on top of the boxplots.

import random

random.seed(123)

top_samples = sample_summary[:10]
data_for_box = []
sample_labels = []

for item in top_samples:
    sample = item[0]
    plant = item[1]
    records = sample_groups[sample]
    output_values = get_valid_values(records, "Output")
    data_for_box.append(output_values)
    sample_labels.append(sample + "\n" + plant + "\nn=" + str(len(output_values)))

plt.figure(figsize=(18, 8))
box = plt.boxplot(data_for_box, tick_labels=sample_labels, patch_artist=True, notch=True, widths=0.55)

for i in range(len(data_for_box)):
    values = data_for_box[i]
    for value in values:
        jitter = random.uniform(-0.08, 0.08)
        plt.scatter(i + 1 + jitter, value, s=30, alpha=0.7)

    mean_value = calculate_mean(values)
    median_value = calculate_median(values)
    plt.text(i + 1, max(values) + 0.2, "mean=" + str(round(mean_value, 2)) + "\nSD=" + str(round(calculate_standard_deviation(values), 2)), ha="center", fontsize=8)

plt.xlabel("Sample / Plant")
plt.ylabel("Output (Gbp)")
plt.title("Output Distribution among Top 10 Samples")
plt.xticks(rotation=45, ha="right")
plt.grid(axis="y", alpha=0.3)
plt.tight_layout()
plt.show()

# 12. Pearson correlation analysis
# Correlations are calculated only from records where all three metrics are valid.

outputs_full = get_valid_values(full_analysis_data, "Output")
n50_full = get_valid_values(full_analysis_data, "ReadN50")
reads_full = get_valid_values(full_analysis_data, "NumberOfReads")

def pearson_correlation(x_values, y_values):
    mean_x = calculate_mean(x_values)
    mean_y = calculate_mean(y_values)
    numerator = 0
    sum_x = 0
    sum_y = 0

    for i in range(len(x_values)):
        dx = x_values[i] - mean_x
        dy = y_values[i] - mean_y
        numerator = numerator + dx * dy
        sum_x = sum_x + dx ** 2
        sum_y = sum_y + dy ** 2

    denominator = math.sqrt(sum_x * sum_y)
    if denominator == 0:
        return None
    return numerator / denominator

corr_output_n50 = pearson_correlation(outputs_full, n50_full)
corr_output_reads = pearson_correlation(outputs_full, reads_full)
corr_n50_reads = pearson_correlation(n50_full, reads_full)

print("Correlation values:")
print("Output vs Read N50:", corr_output_n50)
print("Output vs Number of Reads:", corr_output_reads)
print("Read N50 vs Number of Reads:", corr_n50_reads)

# 13. Correlation heatmap using matplotlib

correlation_matrix = [[1.0, corr_output_n50, corr_output_reads], [corr_output_n50, 1.0, corr_n50_reads], [corr_output_reads, corr_n50_reads, 1.0]]

labels = ["Output", "Read N50", "Number of Reads"]

plt.figure(figsize=(6, 5))
plt.imshow(correlation_matrix, vmin=-1, vmax=1, cmap="coolwarm")
plt.colorbar()
plt.xticks([0, 1, 2], labels, rotation=45, ha="right")
plt.yticks([0, 1, 2], labels)

for i in range(3):
    for j in range(3):
        plt.text(j, i, round(correlation_matrix[i][j], 2), ha="center", va="center", color="black")

plt.title("Correlation Heatmap")
plt.tight_layout()
plt.show()

# 14. Prepare R9.4.1 and R10.4.1 groups for statistical testing
# Each metric is filtered separately so missing values in one metric do not remove data from another metric.

r9_records = flowcell_groups.get("R9.4.1", [])
r10_records = flowcell_groups.get("R10.4.1", [])

r9_output = get_valid_values(r9_records, "Output")
r10_output = get_valid_values(r10_records, "Output")
r9_n50 = get_valid_values(r9_records, "ReadN50")
r10_n50 = get_valid_values(r10_records, "ReadN50")
r9_reads = get_valid_values(r9_records, "NumberOfReads")
r10_reads = get_valid_values(r10_records, "NumberOfReads")

print("R9 Output records:", len(r9_output))
print("R10 Output records:", len(r10_output))
print("R9 Read N50 records:", len(r9_n50))
print("R10 Read N50 records:", len(r10_n50))
print("R9 Number of Reads records:", len(r9_reads))
print("R10 Number of Reads records:", len(r10_reads))

# 15. Shapiro-Wilk normality test
# p < 0.05 means evidence against normality.

from scipy.stats import shapiro

normality_results = [["Output", "R9.4.1", shapiro(r9_output)[1]], ["Output", "R10.4.1", shapiro(r10_output)[1]], ["Read N50", "R9.4.1", shapiro(r9_n50)[1]],["Read N50", "R10.4.1", shapiro(r10_n50)[1]]]

print("Shapiro-Wilk normality test")
print("Metric\tFlowCellType\tp-value\tConclusion")

for result in normality_results:
    metric = result[0]
    flow_type = result[1]
    p_value = result[2]
    if p_value < 0.05:
        conclusion = "Not normal"
    else:
        conclusion = "No evidence against normality"
    print(metric, "\t", flow_type, "\t", p_value, "\t", conclusion)

# 16. Welch t-test
# Welch t-test is used instead of Student's t-test because it does not assume equal variances.

from scipy.stats import ttest_ind

t_stat_output, t_p_output = ttest_ind(r9_output, r10_output, equal_var=False)
t_stat_n50, t_p_n50 = ttest_ind(r9_n50, r10_n50, equal_var=False)

print("Welch t-test Results")
print("Metric\tT-statistic\tP-value\tConclusion")

for metric, statistic, p_value in [["Output", t_stat_output, t_p_output], ["Read N50", t_stat_n50, t_p_n50]]:
    conclusion = "Significant" if p_value < 0.05 else "Not significant"
    print(metric, "\t", statistic, "\t", p_value, "\t", conclusion)

# 17. Mann-Whitney U test
# This is the main non-parametric comparison because Output is not normally distributed.

from scipy.stats import mannwhitneyu

u_stat_output, u_p_output = mannwhitneyu(r9_output, r10_output)
u_stat_n50, u_p_n50 = mannwhitneyu(r9_n50, r10_n50)

print("Mann-Whitney U test Results")
print("Metric\tU-statistic\tP-value\tConclusion")

for metric, statistic, p_value in [["Output", u_stat_output, u_p_output], ["Read N50", u_stat_n50, u_p_n50]]:
    conclusion = "Significant" if p_value < 0.05 else "Not significant"
    print(metric, "\t", statistic, "\t", p_value, "\t", conclusion)

# 18. Normal probability plots
# These plots visually check whether the data follow a normal distribution.

import matplotlib.pyplot as plt
from scipy.stats import probplot

qq_data = [[r9_output, "Normal Probability Plot: Output R9.4.1"], [r10_output, "Normal Probability Plot: Output R10.4.1"], [r9_n50, "Normal Probability Plot: Read N50 R9.4.1"], [r10_n50, "Normal Probability Plot: Read N50 R10.4.1"]]

for item in qq_data:
    plt.figure(figsize=(6, 5))
    probplot(item[0], dist="norm", plot=plt)
    plt.title(item[1])
    plt.xlabel("Theoretical Quantiles")
    plt.ylabel("Sample Quantiles")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()
# 19. Final summary of the revised analysis
# This block prints the main values that should be reported.

print("Summary of Revised ONT Flow Cell Analysis")
print("Parsed records:", len(all_records))
print("Records with all three valid metrics:", len(full_analysis_data))
print("R9 Output records:", len(r9_output))
print("R10 Output records:", len(r10_output))

print("\nFlow cell means with standard deviation")
for flow_type in flowcell_groups:
    records = flowcell_groups[flow_type]
    output_values = get_valid_values(records, "Output")
    n50_values_group = get_valid_values(records, "ReadN50")
    read_values = get_valid_values(records, "NumberOfReads")
    print(flow_type, "Mean Output =", format_number(calculate_mean(output_values), 2), "+/-", format_number(calculate_standard_deviation(output_values), 2), "Gbp")
    print(flow_type, "Mean Read N50 =", format_number(calculate_mean(n50_values_group), 0), "+/-", format_number(calculate_standard_deviation(n50_values_group), 0), "bp")
    print(flow_type, "Mean Reads =", format_number(calculate_mean(read_values), 0), "+/-", format_number(calculate_standard_deviation(read_values), 0))

print("\nStatistical tests")
print("Welch t-test Output p-value:", t_p_output)
print("Welch t-test Read N50 p-value:", t_p_n50)
print("Mann-Whitney Output p-value:", u_p_output)
print("Mann-Whitney Read N50 p-value:", u_p_n50)

print("\nInterpretation note")
print("Higher Output should be interpreted together with standard deviation, Read N50, and Number of Reads.")
print("If a sample has high Output but low Read N50, the yield is likely driven more by read abundance than by longer reads.")

# 20. AI Usage Statement
# AI tools were used to support code organization, language editing,
# code execution, and result checking. 
# Statistical interpretation and final review were performed by the user.
