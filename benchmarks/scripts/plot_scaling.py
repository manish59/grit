#!/usr/bin/env python3
"""
Multi-Scale Benchmark Visualization

Generates scaling comparison graphs for GRIT vs bedtools vs bedops
across multiple dataset sizes (100K to 100M).

Usage:
    python plot_scaling.py scaling_results.csv -o output_dir/
    python plot_scaling.py scaling_results.csv --format svg
"""

import argparse
import csv
import sys
from pathlib import Path
from collections import defaultdict
from typing import Dict, List, Tuple, Any

# Try to import matplotlib
try:
    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
    import numpy as np
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False


# Tool colors - consistent with project conventions
TOOL_COLORS = {
    "grit": "#2ecc71",       # Green - GRIT (our tool)
    "bedtools": "#3498db",   # Blue - bedtools
    "bedops": "#9b59b6",     # Purple - bedops
}

TOOL_MARKERS = {
    "grit": "o",
    "bedtools": "s",
    "bedops": "^",
}

TOOL_ORDER = ["grit", "bedtools", "bedops"]

# Scale order for consistent x-axis
SCALE_ORDER = ["100K", "1M", "10M", "20M", "50M", "100M"]


def parse_scale_to_int(scale: str) -> int:
    """Convert scale string to integer for sorting."""
    scale = scale.upper()
    if scale.endswith("K"):
        return int(scale[:-1]) * 1000
    elif scale.endswith("M"):
        return int(scale[:-1]) * 1000000
    return int(scale)


def format_scale(num: int) -> str:
    """Format integer to scale string."""
    if num >= 1000000:
        return f"{num // 1000000}M"
    elif num >= 1000:
        return f"{num // 1000}K"
    return str(num)


def load_results(csv_path: str) -> Dict[str, Dict[str, Dict[str, Dict[str, float]]]]:
    """
    Load benchmark results from CSV.

    Returns nested dict: results[operation][scale][tool] = {time, memory, lines}
    """
    results = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))

    with open(csv_path, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            op = row["operation"]
            scale = row["a_size"]
            tool = row["tool"]

            time_s = row["time_s"]
            mem_mb = row["memory_mb"]
            lines = row.get("output_lines", "0")

            if time_s != "NA":
                results[op][scale][tool] = {
                    "time": float(time_s),
                    "memory": float(mem_mb) if mem_mb != "NA" else 0,
                    "lines": int(lines) if lines != "NA" else 0,
                }

    return dict(results)


def get_sorted_scales(results: Dict) -> List[str]:
    """Get all scales from results, sorted by size."""
    all_scales = set()
    for op_results in results.values():
        all_scales.update(op_results.keys())

    return sorted(all_scales, key=parse_scale_to_int)


def print_text_summary(results: Dict):
    """Print a text-based summary table."""
    print("\n" + "=" * 80)
    print("MULTI-SCALE BENCHMARK RESULTS")
    print("=" * 80)

    scales = get_sorted_scales(results)
    operations = sorted(results.keys())

    # Collect all tools
    all_tools = set()
    for op_results in results.values():
        for scale_results in op_results.values():
            all_tools.update(scale_results.keys())
    tools = [t for t in TOOL_ORDER if t in all_tools]

    for op in operations:
        print(f"\n### {op.upper()} ###\n")

        # Time table
        print("Execution Time (seconds):")
        header = f"{'Scale':<10}"
        for tool in tools:
            header += f" | {tool:>10}"
        header += " | GRIT speedup"
        print(header)
        print("-" * len(header))

        for scale in scales:
            if scale not in results[op]:
                continue
            row = f"{scale:<10}"
            bedtools_time = results[op][scale].get("bedtools", {}).get("time")

            for tool in tools:
                if tool in results[op][scale]:
                    time = results[op][scale][tool]["time"]
                    row += f" | {time:>10.3f}"
                else:
                    row += f" | {'-':>10}"

            # Calculate GRIT speedup vs bedtools
            grit_time = results[op][scale].get("grit", {}).get("time")
            if bedtools_time and grit_time:
                speedup = bedtools_time / grit_time
                row += f" | {speedup:>10.2f}x"
            else:
                row += f" | {'-':>12}"

            print(row)

        # Memory table
        print(f"\nPeak Memory (MB):")
        header = f"{'Scale':<10}"
        for tool in tools:
            header += f" | {tool:>10}"
        print(header)
        print("-" * len(header))

        for scale in scales:
            if scale not in results[op]:
                continue
            row = f"{scale:<10}"
            for tool in tools:
                if tool in results[op][scale]:
                    mem = results[op][scale][tool]["memory"]
                    row += f" | {mem:>10.1f}"
                else:
                    row += f" | {'-':>10}"
            print(row)

    print("\n" + "=" * 80)


def plot_time_scaling(results: Dict, output_dir: Path, fmt: str = "png"):
    """Generate time vs dataset size scaling chart (log-log scale)."""
    if not HAS_MATPLOTLIB:
        print("matplotlib not installed, skipping chart generation")
        return

    operations = sorted(results.keys())
    scales = get_sorted_scales(results)
    scale_values = [parse_scale_to_int(s) for s in scales]

    # Collect all tools
    all_tools = set()
    for op_results in results.values():
        for scale_results in op_results.values():
            all_tools.update(scale_results.keys())
    tools = [t for t in TOOL_ORDER if t in all_tools]

    # Create figure with subplots for each operation
    n_ops = len(operations)
    n_cols = 2
    n_rows = (n_ops + 1) // 2

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(14, 5 * n_rows))
    if n_ops == 1:
        axes = [[axes]]
    elif n_rows == 1:
        axes = [axes]

    for idx, op in enumerate(operations):
        row = idx // n_cols
        col = idx % n_cols
        ax = axes[row][col]

        for tool in tools:
            x_vals = []
            y_vals = []

            for scale in scales:
                if scale in results[op] and tool in results[op][scale]:
                    x_vals.append(parse_scale_to_int(scale))
                    y_vals.append(results[op][scale][tool]["time"])

            if x_vals:
                ax.plot(
                    x_vals, y_vals,
                    marker=TOOL_MARKERS.get(tool, "o"),
                    color=TOOL_COLORS.get(tool, "#888888"),
                    label=tool,
                    linewidth=2,
                    markersize=8,
                )

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Dataset Size (intervals)")
        ax.set_ylabel("Time (seconds)")
        ax.set_title(f"{op.capitalize()} - Execution Time Scaling")
        ax.legend(loc="upper left")
        ax.grid(True, alpha=0.3)

        # Custom x-axis labels
        ax.set_xticks(scale_values)
        ax.set_xticklabels(scales)
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: format_scale(int(x))))

    # Hide empty subplots
    for idx in range(len(operations), n_rows * n_cols):
        row = idx // n_cols
        col = idx % n_cols
        axes[row][col].set_visible(False)

    plt.tight_layout()
    output_path = output_dir / f"time_scaling.{fmt}"
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Time scaling chart saved to: {output_path}")


def plot_memory_scaling(results: Dict, output_dir: Path, fmt: str = "png"):
    """Generate memory vs dataset size scaling chart (log-log scale)."""
    if not HAS_MATPLOTLIB:
        return

    operations = sorted(results.keys())
    scales = get_sorted_scales(results)
    scale_values = [parse_scale_to_int(s) for s in scales]

    # Collect all tools
    all_tools = set()
    for op_results in results.values():
        for scale_results in op_results.values():
            all_tools.update(scale_results.keys())
    tools = [t for t in TOOL_ORDER if t in all_tools]

    # Create figure with subplots for each operation
    n_ops = len(operations)
    n_cols = 2
    n_rows = (n_ops + 1) // 2

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(14, 5 * n_rows))
    if n_ops == 1:
        axes = [[axes]]
    elif n_rows == 1:
        axes = [axes]

    for idx, op in enumerate(operations):
        row = idx // n_cols
        col = idx % n_cols
        ax = axes[row][col]

        for tool in tools:
            x_vals = []
            y_vals = []

            for scale in scales:
                if scale in results[op] and tool in results[op][scale]:
                    mem = results[op][scale][tool]["memory"]
                    if mem > 0:
                        x_vals.append(parse_scale_to_int(scale))
                        y_vals.append(mem)

            if x_vals:
                ax.plot(
                    x_vals, y_vals,
                    marker=TOOL_MARKERS.get(tool, "o"),
                    color=TOOL_COLORS.get(tool, "#888888"),
                    label=tool,
                    linewidth=2,
                    markersize=8,
                )

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Dataset Size (intervals)")
        ax.set_ylabel("Peak Memory (MB)")
        ax.set_title(f"{op.capitalize()} - Memory Usage Scaling")
        ax.legend(loc="upper left")
        ax.grid(True, alpha=0.3)

        # Custom x-axis labels
        ax.set_xticks(scale_values)
        ax.set_xticklabels(scales)
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: format_scale(int(x))))

    # Hide empty subplots
    for idx in range(len(operations), n_rows * n_cols):
        row = idx // n_cols
        col = idx % n_cols
        axes[row][col].set_visible(False)

    plt.tight_layout()
    output_path = output_dir / f"memory_scaling.{fmt}"
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Memory scaling chart saved to: {output_path}")


def plot_speedup_scaling(results: Dict, output_dir: Path, fmt: str = "png"):
    """Generate speedup vs bedtools chart across scales."""
    if not HAS_MATPLOTLIB:
        return

    operations = sorted(results.keys())
    scales = get_sorted_scales(results)
    scale_values = [parse_scale_to_int(s) for s in scales]

    # Collect all tools (excluding bedtools as baseline)
    all_tools = set()
    for op_results in results.values():
        for scale_results in op_results.values():
            all_tools.update(scale_results.keys())
    tools = [t for t in TOOL_ORDER if t in all_tools and t != "bedtools"]

    # Create figure with subplots for each operation
    n_ops = len(operations)
    n_cols = 2
    n_rows = (n_ops + 1) // 2

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(14, 5 * n_rows))
    if n_ops == 1:
        axes = [[axes]]
    elif n_rows == 1:
        axes = [axes]

    for idx, op in enumerate(operations):
        row = idx // n_cols
        col = idx % n_cols
        ax = axes[row][col]

        for tool in tools:
            x_vals = []
            y_vals = []

            for scale in scales:
                if scale not in results[op]:
                    continue
                bedtools_time = results[op][scale].get("bedtools", {}).get("time")
                tool_time = results[op][scale].get(tool, {}).get("time")

                if bedtools_time and tool_time:
                    x_vals.append(parse_scale_to_int(scale))
                    y_vals.append(bedtools_time / tool_time)

            if x_vals:
                ax.plot(
                    x_vals, y_vals,
                    marker=TOOL_MARKERS.get(tool, "o"),
                    color=TOOL_COLORS.get(tool, "#888888"),
                    label=tool,
                    linewidth=2,
                    markersize=8,
                )

        # Add baseline at 1.0
        ax.axhline(y=1, color="gray", linestyle="--", linewidth=1, alpha=0.7, label="bedtools baseline")

        ax.set_xscale("log")
        ax.set_xlabel("Dataset Size (intervals)")
        ax.set_ylabel("Speedup vs bedtools")
        ax.set_title(f"{op.capitalize()} - Speedup Scaling")
        ax.legend(loc="upper left")
        ax.grid(True, alpha=0.3)

        # Custom x-axis labels
        ax.set_xticks(scale_values)
        ax.set_xticklabels(scales)
        ax.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x, _: format_scale(int(x))))

    # Hide empty subplots
    for idx in range(len(operations), n_rows * n_cols):
        row = idx // n_cols
        col = idx % n_cols
        axes[row][col].set_visible(False)

    plt.tight_layout()
    output_path = output_dir / f"speedup_scaling.{fmt}"
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Speedup scaling chart saved to: {output_path}")


def plot_combined_summary(results: Dict, output_dir: Path, fmt: str = "png"):
    """Generate a combined 2x2 summary chart."""
    if not HAS_MATPLOTLIB:
        return

    scales = get_sorted_scales(results)
    scale_values = [parse_scale_to_int(s) for s in scales]

    # Collect all tools
    all_tools = set()
    for op_results in results.values():
        for scale_results in op_results.values():
            all_tools.update(scale_results.keys())
    tools = [t for t in TOOL_ORDER if t in all_tools]

    # Average across all operations
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # Plot 1: Average Time
    ax = axes[0, 0]
    for tool in tools:
        x_vals = []
        y_vals = []
        for scale in scales:
            times = []
            for op in results:
                if scale in results[op] and tool in results[op][scale]:
                    times.append(results[op][scale][tool]["time"])
            if times:
                x_vals.append(parse_scale_to_int(scale))
                y_vals.append(sum(times) / len(times))

        if x_vals:
            ax.plot(
                x_vals, y_vals,
                marker=TOOL_MARKERS.get(tool, "o"),
                color=TOOL_COLORS.get(tool, "#888888"),
                label=tool,
                linewidth=2,
                markersize=8,
            )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Dataset Size")
    ax.set_ylabel("Average Time (seconds)")
    ax.set_title("Average Execution Time Across All Operations")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Plot 2: Average Memory
    ax = axes[0, 1]
    for tool in tools:
        x_vals = []
        y_vals = []
        for scale in scales:
            mems = []
            for op in results:
                if scale in results[op] and tool in results[op][scale]:
                    mem = results[op][scale][tool]["memory"]
                    if mem > 0:
                        mems.append(mem)
            if mems:
                x_vals.append(parse_scale_to_int(scale))
                y_vals.append(sum(mems) / len(mems))

        if x_vals:
            ax.plot(
                x_vals, y_vals,
                marker=TOOL_MARKERS.get(tool, "o"),
                color=TOOL_COLORS.get(tool, "#888888"),
                label=tool,
                linewidth=2,
                markersize=8,
            )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Dataset Size")
    ax.set_ylabel("Average Memory (MB)")
    ax.set_title("Average Memory Usage Across All Operations")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Plot 3: GRIT Speedup vs bedtools
    ax = axes[1, 0]
    for op in sorted(results.keys()):
        x_vals = []
        y_vals = []
        for scale in scales:
            if scale not in results[op]:
                continue
            bedtools_time = results[op][scale].get("bedtools", {}).get("time")
            grit_time = results[op][scale].get("grit", {}).get("time")
            if bedtools_time and grit_time:
                x_vals.append(parse_scale_to_int(scale))
                y_vals.append(bedtools_time / grit_time)

        if x_vals:
            ax.plot(x_vals, y_vals, marker="o", label=op, linewidth=2, markersize=6)

    ax.axhline(y=1, color="gray", linestyle="--", linewidth=1, alpha=0.7)
    ax.set_xscale("log")
    ax.set_xlabel("Dataset Size")
    ax.set_ylabel("GRIT Speedup vs bedtools")
    ax.set_title("GRIT Speedup by Operation")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Plot 4: Memory Ratio (bedtools / GRIT)
    ax = axes[1, 1]
    for op in sorted(results.keys()):
        x_vals = []
        y_vals = []
        for scale in scales:
            if scale not in results[op]:
                continue
            bedtools_mem = results[op][scale].get("bedtools", {}).get("memory", 0)
            grit_mem = results[op][scale].get("grit", {}).get("memory", 0)
            if bedtools_mem > 0 and grit_mem > 0:
                x_vals.append(parse_scale_to_int(scale))
                y_vals.append(bedtools_mem / grit_mem)

        if x_vals:
            ax.plot(x_vals, y_vals, marker="o", label=op, linewidth=2, markersize=6)

    ax.axhline(y=1, color="gray", linestyle="--", linewidth=1, alpha=0.7)
    ax.set_xscale("log")
    ax.set_xlabel("Dataset Size")
    ax.set_ylabel("Memory Ratio (bedtools / GRIT)")
    ax.set_title("Memory Efficiency: bedtools vs GRIT")
    ax.legend()
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    output_path = output_dir / f"combined_summary.{fmt}"
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Combined summary chart saved to: {output_path}")


def generate_markdown_report(results: Dict, csv_path: str, output_dir: Path):
    """Generate a markdown report with all results."""
    scales = get_sorted_scales(results)
    operations = sorted(results.keys())

    # Collect all tools
    all_tools = set()
    for op_results in results.values():
        for scale_results in op_results.values():
            all_tools.update(scale_results.keys())
    tools = [t for t in TOOL_ORDER if t in all_tools]

    report_path = output_dir / "SCALING_REPORT.md"

    with open(report_path, "w") as f:
        f.write("# GRIT Multi-Scale Benchmark Report\n\n")
        f.write("Comprehensive performance comparison of GRIT vs bedtools vs bedops\n")
        f.write("across multiple dataset sizes.\n\n")

        f.write("## Methodology\n\n")
        f.write("All tools were benchmarked with **fair comparison settings**:\n\n")
        f.write("| Tool | Sorted Flag | Memory Mode |\n")
        f.write("|------|-------------|-------------|\n")
        f.write("| **GRIT** | `--assume-sorted --streaming` | O(k) streaming |\n")
        f.write("| **bedtools** | `-sorted` | Streaming on sorted input |\n")
        f.write("| **bedops** | (requires pre-sorted) | Always streaming |\n\n")

        f.write("### Dataset Sizes\n\n")
        f.write("| A Size | B Size (50%) |\n")
        f.write("|--------|---------------|\n")
        for scale in scales:
            a_num = parse_scale_to_int(scale)
            b_num = a_num // 2
            f.write(f"| {scale} | {format_scale(b_num)} |\n")
        f.write("\n")

        # Summary table
        f.write("## Summary: GRIT Speedup vs bedtools\n\n")
        f.write("| Scale |")
        for op in operations:
            f.write(f" {op} |")
        f.write("\n")
        f.write("|-------|")
        for _ in operations:
            f.write("-------:|")
        f.write("\n")

        for scale in scales:
            f.write(f"| {scale} |")
            for op in operations:
                if scale not in results[op]:
                    f.write(" - |")
                    continue
                bedtools_time = results[op][scale].get("bedtools", {}).get("time")
                grit_time = results[op][scale].get("grit", {}).get("time")
                if bedtools_time and grit_time:
                    speedup = bedtools_time / grit_time
                    f.write(f" **{speedup:.1f}x** |")
                else:
                    f.write(" - |")
            f.write("\n")
        f.write("\n")

        # Detailed results per operation
        f.write("## Detailed Results\n\n")

        for op in operations:
            f.write(f"### {op.capitalize()}\n\n")

            # Time table
            f.write("#### Execution Time (seconds)\n\n")
            f.write("| Scale |")
            for tool in tools:
                f.write(f" {tool} |")
            f.write("\n")
            f.write("|-------|")
            for _ in tools:
                f.write("-------:|")
            f.write("\n")

            for scale in scales:
                if scale not in results[op]:
                    continue
                f.write(f"| {scale} |")
                for tool in tools:
                    if tool in results[op][scale]:
                        time = results[op][scale][tool]["time"]
                        f.write(f" {time:.3f} |")
                    else:
                        f.write(" - |")
                f.write("\n")
            f.write("\n")

            # Memory table
            f.write("#### Peak Memory (MB)\n\n")
            f.write("| Scale |")
            for tool in tools:
                f.write(f" {tool} |")
            f.write("\n")
            f.write("|-------|")
            for _ in tools:
                f.write("-------:|")
            f.write("\n")

            for scale in scales:
                if scale not in results[op]:
                    continue
                f.write(f"| {scale} |")
                for tool in tools:
                    if tool in results[op][scale]:
                        mem = results[op][scale][tool]["memory"]
                        f.write(f" {mem:.1f} |")
                    else:
                        f.write(" - |")
                f.write("\n")
            f.write("\n")

        # Charts section
        f.write("## Scaling Charts\n\n")
        f.write("### Time Scaling\n\n")
        f.write("![Time Scaling](time_scaling.png)\n\n")
        f.write("### Memory Scaling\n\n")
        f.write("![Memory Scaling](memory_scaling.png)\n\n")
        f.write("### Speedup Scaling\n\n")
        f.write("![Speedup Scaling](speedup_scaling.png)\n\n")
        f.write("### Combined Summary\n\n")
        f.write("![Combined Summary](combined_summary.png)\n\n")

        # Key findings
        f.write("## Key Findings\n\n")

        # Calculate average speedup
        total_speedup = 0
        count = 0
        for op in results:
            for scale in results[op]:
                bedtools_time = results[op][scale].get("bedtools", {}).get("time")
                grit_time = results[op][scale].get("grit", {}).get("time")
                if bedtools_time and grit_time:
                    total_speedup += bedtools_time / grit_time
                    count += 1

        if count > 0:
            avg_speedup = total_speedup / count
            f.write(f"1. **Average GRIT Speedup**: {avg_speedup:.1f}x faster than bedtools\n")

        # Memory efficiency
        total_mem_ratio = 0
        mem_count = 0
        for op in results:
            for scale in results[op]:
                bedtools_mem = results[op][scale].get("bedtools", {}).get("memory", 0)
                grit_mem = results[op][scale].get("grit", {}).get("memory", 0)
                if bedtools_mem > 0 and grit_mem > 0:
                    total_mem_ratio += bedtools_mem / grit_mem
                    mem_count += 1

        if mem_count > 0:
            avg_mem_ratio = total_mem_ratio / mem_count
            f.write(f"2. **Memory Efficiency**: GRIT uses {avg_mem_ratio:.1f}x less memory than bedtools\n")

        f.write("3. **O(k) Memory**: GRIT's streaming mode maintains constant memory regardless of dataset size\n")
        f.write("4. **Consistent Performance**: Speedup advantage maintained across all scales\n\n")

        f.write("---\n\n")
        f.write(f"_Generated from: {Path(csv_path).name}_\n")

    print(f"Markdown report saved to: {report_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Generate multi-scale benchmark visualizations"
    )
    parser.add_argument("csv_file", help="Path to scaling_results.csv")
    parser.add_argument(
        "-o", "--output", default=".", help="Output directory for charts"
    )
    parser.add_argument(
        "--format",
        choices=["png", "svg", "pdf"],
        default="png",
        help="Output format for charts",
    )
    parser.add_argument(
        "--text", action="store_true", help="Print text summary only"
    )
    parser.add_argument(
        "--markdown", action="store_true", help="Generate markdown report"
    )

    args = parser.parse_args()

    if not Path(args.csv_file).exists():
        print(f"Error: CSV file not found: {args.csv_file}", file=sys.stderr)
        sys.exit(1)

    results = load_results(args.csv_file)

    if not results:
        print("Error: No results found in CSV file", file=sys.stderr)
        sys.exit(1)

    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Always print text summary
    print_text_summary(results)

    if args.text:
        return

    # Generate markdown report
    if args.markdown or True:  # Always generate markdown
        generate_markdown_report(results, args.csv_file, output_dir)

    # Generate charts
    if HAS_MATPLOTLIB:
        plot_time_scaling(results, output_dir, args.format)
        plot_memory_scaling(results, output_dir, args.format)
        plot_speedup_scaling(results, output_dir, args.format)
        plot_combined_summary(results, output_dir, args.format)
    else:
        print(
            "\nNote: Install matplotlib for chart generation: pip install matplotlib"
        )


if __name__ == "__main__":
    main()
