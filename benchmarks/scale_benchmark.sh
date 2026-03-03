#!/usr/bin/env bash
#############################################################################
# GRIT Multi-Scale Benchmark Suite
#
# Comprehensive benchmarking across 6 dataset scales (100K to 100M)
# comparing GRIT, bedtools, and bedops with fair methodology.
#
# All tools use pre-sorted input with their optimal sorted-input flags:
#   - GRIT: --assume-sorted --streaming (O(k) memory)
#   - bedtools: -sorted (streaming on sorted input)
#   - bedops: (requires pre-sorted, no flag needed)
#
# Usage:
#   ./scale_benchmark.sh               Run all scales (100K to 100M)
#   ./scale_benchmark.sh run 1M        Run specific scale
#   ./scale_benchmark.sh quick         Quick test (100K only)
#   ./scale_benchmark.sh plot          Generate graphs from results
#
#############################################################################

set -euo pipefail

BENCH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="$BENCH_DIR/data"
RESULTS_DIR="$BENCH_DIR/results/scaling"
SCRIPTS_DIR="$BENCH_DIR/scripts"

# Source common functions
source "$BENCH_DIR/scripts/common.sh"

# Colors
if [[ -t 1 ]]; then
  GREEN='\033[0;32m'
  RED='\033[0;31m'
  YELLOW='\033[0;33m'
  CYAN='\033[0;36m'
  BOLD='\033[1m'
  NC='\033[0m'
else
  GREEN='' RED='' YELLOW='' CYAN='' BOLD='' NC=''
fi

# Benchmark configuration
SCALES="100K 1M 10M 20M 50M 100M"
OPERATIONS="intersect merge coverage window"

# Tools to benchmark
TOOLS="grit bedtools bedops"

#############################################################################
# Utility Functions
#############################################################################

log_info() {
  echo -e "${CYAN}[INFO]${NC} $*" >&2
}

log_success() {
  echo -e "${GREEN}[DONE]${NC} $*" >&2
}

log_warn() {
  echo -e "${YELLOW}[WARN]${NC} $*" >&2
}

log_error() {
  echo -e "${RED}[ERROR]${NC} $*" >&2
}

parse_scale() {
  local size="$1"
  local num="${size%[KkMm]}"
  local suffix="${size: -1}"

  case "$suffix" in
    K|k) echo $((num * 1000)) ;;
    M|m) echo $((num * 1000000)) ;;
    *)   echo "$size" ;;
  esac
}

format_scale() {
  local num="$1"
  if (( num >= 1000000 )); then
    echo "$((num / 1000000))M"
  elif (( num >= 1000 )); then
    echo "$((num / 1000))K"
  else
    echo "$num"
  fi
}

format_time() {
  local seconds="$1"
  if (( $(echo "$seconds < 0.01" | bc -l) )); then
    printf "%.4fs" "$seconds"
  elif (( $(echo "$seconds < 1" | bc -l) )); then
    printf "%.3fs" "$seconds"
  elif (( $(echo "$seconds < 60" | bc -l) )); then
    printf "%.2fs" "$seconds"
  else
    local mins=$(echo "$seconds / 60" | bc)
    local secs=$(echo "$seconds - $mins * 60" | bc)
    printf "%dm%.1fs" "$mins" "$secs"
  fi
}

format_memory() {
  local mb="$1"
  if (( $(echo "$mb < 1" | bc -l) )); then
    printf "%.2f MB" "$mb"
  elif (( $(echo "$mb < 1024" | bc -l) )); then
    printf "%.1f MB" "$mb"
  else
    printf "%.2f GB" "$(echo "$mb / 1024" | bc -l)"
  fi
}

extract_metrics() {
  local time_file="$1"

  if [[ "$(uname)" == "Darwin" ]]; then
    TIME_SEC=$(grep "real" "$time_file" 2>/dev/null | awk '{print $1}' || echo "0")
    local rss_bytes=$(grep "maximum resident set size" "$time_file" 2>/dev/null | awk '{print $1}' || echo "0")
    TIME_RSS_MB=$(echo "scale=2; $rss_bytes / 1048576" | bc)
  else
    TIME_SEC=$(grep "Elapsed" "$time_file" 2>/dev/null | sed 's/.*: //' | \
      awk -F: '{if(NF==3)print $1*3600+$2*60+$3; else if(NF==2)print $1*60+$2; else print $1}' || echo "0")
    local rss_kb=$(grep "Maximum resident set size" "$time_file" 2>/dev/null | awk '{print $NF}' || echo "0")
    TIME_RSS_MB=$(echo "scale=2; $rss_kb / 1024" | bc)
  fi
}

#############################################################################
# Tool Detection
#############################################################################

detect_grit() {
  if [[ -n "${GRIT_BIN:-}" && -x "$GRIT_BIN" ]]; then
    echo "$GRIT_BIN"
  elif [[ -x "$HOME/Projects/bedtools-rs/target/release/grit" ]]; then
    echo "$HOME/Projects/bedtools-rs/target/release/grit"
  elif [[ -x "$BENCH_DIR/../target/release/grit" ]]; then
    echo "$BENCH_DIR/../target/release/grit"
  elif command -v grit >/dev/null 2>&1; then
    command -v grit
  else
    return 1
  fi
}

detect_bedtools() {
  command -v bedtools >/dev/null 2>&1 && command -v bedtools
}

detect_bedops() {
  command -v bedops >/dev/null 2>&1 && command -v bedops
}

#############################################################################
# Data Generation
#############################################################################

generate_scale_data() {
  local a_size="$1"
  local b_size="$2"

  local a_count=$(parse_scale "$a_size")
  local b_count=$(parse_scale "$b_size")

  local size_spec="${a_size}_${b_size}"
  local data_subdir="$DATA_DIR/${size_spec}/uniform"
  mkdir -p "$data_subdir"

  local genome_file="$data_subdir/genome.txt"
  local file_a="$data_subdir/A.bed"
  local file_b="$data_subdir/B.bed"
  local file_a_sorted="$data_subdir/A.sorted.bed"
  local file_b_sorted="$data_subdir/B.sorted.bed"

  # Create genome file
  if [[ ! -f "$genome_file" ]]; then
    create_genome_file "$genome_file" > /dev/null
  fi

  # Generate A file
  if [[ ! -f "$file_a_sorted" ]]; then
    if [[ ! -f "$file_a" ]]; then
      log_info "Generating $a_size intervals for A..."
      bedtools random -l 150 -n "$a_count" -seed 42 -g "$genome_file" > "$file_a"
    fi
    log_info "Sorting A..."
    LC_ALL=C sort -k1,1 -k2,2n "$file_a" > "$file_a_sorted"
    rm -f "$file_a"  # Remove unsorted to save space
  fi

  # Generate B file
  if [[ ! -f "$file_b_sorted" ]]; then
    if [[ ! -f "$file_b" ]]; then
      log_info "Generating $b_size intervals for B..."
      bedtools random -l 500 -n "$b_count" -seed 123 -g "$genome_file" > "$file_b"
    fi
    log_info "Sorting B..."
    LC_ALL=C sort -k1,1 -k2,2n "$file_b" > "$file_b_sorted"
    rm -f "$file_b"  # Remove unsorted to save space
  fi

  echo "$data_subdir"
}

#############################################################################
# Tool Runners - Fair Comparison with Optimal Flags
#############################################################################

run_grit_op() {
  local op="$1"
  local file_a="$2"
  local file_b="$3"
  local output="$4"
  local time_file="$5"

  local grit_bin
  grit_bin=$(detect_grit) || return 1

  local TIME_CMD=$(detect_time_cmd)

  # Use --assume-sorted for all operations, --streaming where available
  case "$op" in
    intersect)
      $TIME_CMD "$grit_bin" intersect -a "$file_a" -b "$file_b" --streaming --assume-sorted > "$output" 2> "$time_file"
      ;;
    merge)
      $TIME_CMD "$grit_bin" merge -i "$file_a" --assume-sorted > "$output" 2> "$time_file"
      ;;
    coverage)
      # coverage doesn't have --streaming flag
      $TIME_CMD "$grit_bin" coverage -a "$file_a" -b "$file_b" --assume-sorted > "$output" 2> "$time_file"
      ;;
    window)
      # window doesn't have --streaming flag
      $TIME_CMD "$grit_bin" window -a "$file_a" -b "$file_b" --assume-sorted > "$output" 2> "$time_file"
      ;;
    *)
      return 1
      ;;
  esac
}

run_bedtools_op() {
  local op="$1"
  local file_a="$2"
  local file_b="$3"
  local output="$4"
  local time_file="$5"

  detect_bedtools >/dev/null || return 1

  local TIME_CMD=$(detect_time_cmd)

  # bedtools uses -sorted flag for streaming mode on sorted input
  case "$op" in
    intersect)
      $TIME_CMD bedtools intersect -a "$file_a" -b "$file_b" -sorted > "$output" 2> "$time_file"
      ;;
    merge)
      $TIME_CMD bedtools merge -i "$file_a" > "$output" 2> "$time_file"
      ;;
    coverage)
      $TIME_CMD bedtools coverage -a "$file_a" -b "$file_b" -sorted > "$output" 2> "$time_file"
      ;;
    window)
      $TIME_CMD bedtools window -a "$file_a" -b "$file_b" > "$output" 2> "$time_file"
      ;;
    *)
      return 1
      ;;
  esac
}

run_bedops_op() {
  local op="$1"
  local file_a="$2"
  local file_b="$3"
  local output="$4"
  local time_file="$5"

  detect_bedops >/dev/null || return 1

  local TIME_CMD=$(detect_time_cmd)

  # bedops requires pre-sorted input (no flag needed)
  # Only supports intersect and merge (no coverage/window)
  case "$op" in
    intersect)
      $TIME_CMD bedops --intersect "$file_a" "$file_b" > "$output" 2> "$time_file"
      ;;
    merge)
      $TIME_CMD bedops --merge "$file_a" > "$output" 2> "$time_file"
      ;;
    coverage|window)
      # bedops doesn't support these operations
      return 1
      ;;
    *)
      return 1
      ;;
  esac
}

#############################################################################
# Benchmark Runner
#############################################################################

run_single_benchmark() {
  local tool="$1"
  local op="$2"
  local file_a="$3"
  local file_b="$4"
  local results_dir="$5"

  local output="$results_dir/${tool}_${op}.out"
  local time_file="$results_dir/${tool}_${op}.time"

  # Run benchmark
  local run_func="run_${tool}_op"
  if $run_func "$op" "$file_a" "$file_b" "$output" "$time_file" 2>/dev/null; then
    extract_metrics "$time_file"
    local output_lines=$(wc -l < "$output" | tr -d ' ')
    echo "$TIME_SEC,$TIME_RSS_MB,$output_lines"
  else
    echo "NA,NA,NA"
  fi
}

run_scale_benchmark() {
  local scale="$1"
  local results_dir="$2"
  local csv_file="$3"

  # Calculate B size as 50% of A size
  local a_count=$(parse_scale "$scale")
  local b_count=$((a_count / 2))
  local b_scale=$(format_scale "$b_count")

  local size_spec="${scale}_${b_scale}"

  echo ""
  echo -e "${BOLD}${CYAN}════════════════════════════════════════════════════════════════${NC}"
  echo -e "${BOLD}${CYAN}  Scale: ${scale} × ${b_scale}${NC}"
  echo -e "${BOLD}${CYAN}════════════════════════════════════════════════════════════════${NC}"

  # Generate data
  local data_dir
  data_dir=$(generate_scale_data "$scale" "$b_scale")

  local file_a="$data_dir/A.sorted.bed"
  local file_b="$data_dir/B.sorted.bed"

  if [[ ! -f "$file_a" || ! -f "$file_b" ]]; then
    log_error "Data files not found: $file_a or $file_b"
    return 1
  fi

  # Create scale results directory
  local scale_results_dir="$results_dir/$size_spec"
  mkdir -p "$scale_results_dir"

  # Run benchmarks for each operation
  for op in $OPERATIONS; do
    echo ""
    echo -e "${BOLD}Operation: $op${NC}"
    echo "────────────────────────────────────────"

    for tool in $TOOLS; do
      local result
      result=$(run_single_benchmark "$tool" "$op" "$file_a" "$file_b" "$scale_results_dir")

      local time_s=$(echo "$result" | cut -d, -f1)
      local mem_mb=$(echo "$result" | cut -d, -f2)
      local lines=$(echo "$result" | cut -d, -f3)

      # Print result immediately
      if [[ "$time_s" != "NA" ]]; then
        printf "  %-10s %8s  %10s  %s lines\n" "$tool:" "$(format_time "$time_s")" "$(format_memory "$mem_mb")" "$lines"
        # Write to CSV
        echo "$scale,$b_scale,$op,$tool,$time_s,$mem_mb,$lines" >> "$csv_file"
      else
        printf "  %-10s %s\n" "$tool:" "N/A (operation not supported)"
      fi
    done
  done
}

#############################################################################
# Main Benchmark Driver
#############################################################################

run_all_scales() {
  local scales="${1:-$SCALES}"

  echo ""
  echo -e "${BOLD}${GREEN}╔══════════════════════════════════════════════════════════════════╗${NC}"
  echo -e "${BOLD}${GREEN}║      GRIT Multi-Scale Benchmark: GRIT vs bedtools vs bedops      ║${NC}"
  echo -e "${BOLD}${GREEN}╚══════════════════════════════════════════════════════════════════╝${NC}"
  echo ""

  # Print system info
  echo -e "${BOLD}System Information:${NC}"
  echo "  OS: $(uname -s) $(uname -r)"
  echo "  CPU: $(sysctl -n machdep.cpu.brand_string 2>/dev/null || grep -m1 'model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2 | xargs || echo 'Unknown')"
  echo "  Memory: $(sysctl -n hw.memsize 2>/dev/null | awk '{printf "%.0f GB", $1/1024/1024/1024}' || free -h 2>/dev/null | awk '/^Mem:/{print $2}' || echo 'Unknown')"
  echo ""

  # Print tool versions
  echo -e "${BOLD}Tool Versions:${NC}"
  local grit_bin=$(detect_grit 2>/dev/null || echo "")
  if [[ -n "$grit_bin" ]]; then
    echo "  GRIT: $("$grit_bin" --version 2>/dev/null | head -1 || echo 'Unknown')"
  else
    log_error "GRIT not found. Build with: cargo build --release"
    exit 1
  fi
  if detect_bedtools >/dev/null 2>&1; then
    echo "  bedtools: $(bedtools --version 2>&1 | head -1)"
  else
    log_warn "bedtools not found"
  fi
  if detect_bedops >/dev/null 2>&1; then
    echo "  bedops: $(bedops --version 2>&1 | head -1 || echo 'installed')"
  else
    log_warn "bedops not found"
  fi
  echo ""

  # Create results directory
  local timestamp=$(date +%Y%m%d_%H%M%S)
  local results_dir="$RESULTS_DIR/$timestamp"
  mkdir -p "$results_dir"

  # Initialize CSV file
  local csv_file="$results_dir/scaling_results.csv"
  echo "a_size,b_size,operation,tool,time_s,memory_mb,output_lines" > "$csv_file"

  echo -e "${BOLD}Scales to benchmark:${NC} $scales"
  echo -e "${BOLD}Operations:${NC} $OPERATIONS"
  echo -e "${BOLD}Results directory:${NC} $results_dir"
  echo ""

  # Run benchmarks for each scale
  for scale in $scales; do
    run_scale_benchmark "$scale" "$results_dir" "$csv_file"
  done

  echo ""
  echo -e "${BOLD}${GREEN}════════════════════════════════════════════════════════════════${NC}"
  echo -e "${BOLD}${GREEN}  Benchmark Complete!${NC}"
  echo -e "${BOLD}${GREEN}════════════════════════════════════════════════════════════════${NC}"
  echo ""
  echo "Results saved to: $csv_file"
  echo ""

  # Print summary table
  print_summary_table "$csv_file"

  # Generate plots if Python is available
  if command -v python3 >/dev/null 2>&1; then
    local plot_script="$SCRIPTS_DIR/plot_scaling.py"
    if [[ -f "$plot_script" ]]; then
      echo ""
      log_info "Generating scaling graphs..."
      python3 "$plot_script" "$csv_file" -o "$results_dir"
    fi
  fi

  echo ""
  echo "To generate graphs manually:"
  echo "  python3 $SCRIPTS_DIR/plot_scaling.py $csv_file -o $results_dir"
}

print_summary_table() {
  local csv_file="$1"

  echo ""
  echo -e "${BOLD}Summary: Average Speedup vs bedtools${NC}"
  echo "══════════════════════════════════════════════════════════════"
  printf "%-10s" "Scale"
  for op in $OPERATIONS; do
    printf " | %-12s" "$op"
  done
  echo ""
  echo "──────────────────────────────────────────────────────────────"

  # Get unique scales from CSV
  local scales=$(tail -n +2 "$csv_file" | cut -d, -f1 | sort -u)

  for scale in $scales; do
    printf "%-10s" "$scale"
    for op in $OPERATIONS; do
      # Get bedtools and grit times
      local bt_time=$(awk -F, -v s="$scale" -v o="$op" '$1==s && $3==o && $4=="bedtools" {print $5}' "$csv_file")
      local grit_time=$(awk -F, -v s="$scale" -v o="$op" '$1==s && $3==o && $4=="grit" {print $5}' "$csv_file")

      if [[ -n "$bt_time" && -n "$grit_time" && "$bt_time" != "NA" && "$grit_time" != "NA" ]]; then
        # Avoid division by zero
        local speedup=$(awk -v bt="$bt_time" -v gr="$grit_time" 'BEGIN {if (gr > 0.001) printf "%.1fx", bt/gr; else print "-"}')
        if [[ "$speedup" != "-" ]]; then
          printf " | ${GREEN}%-12s${NC}" "$speedup"
        else
          printf " | %-12s" "-"
        fi
      else
        printf " | %-12s" "-"
      fi
    done
    echo ""
  done

  echo "══════════════════════════════════════════════════════════════"
}

#############################################################################
# Usage and Main
#############################################################################

usage() {
  cat <<EOF
GRIT Multi-Scale Benchmark Suite

Compare GRIT against bedtools and bedops across multiple dataset sizes.

Usage:
  $0                              Run all scales (100K to 100M)
  $0 run <scale>                  Run specific scale (e.g., 1M, 10M)
  $0 quick                        Quick test (100K only)
  $0 medium                       Medium test (100K, 1M, 10M)
  $0 plot <csv_file>              Generate graphs from results
  $0 clean                        Remove generated data files

Scales: 100K, 1M, 10M, 20M, 50M, 100M

Operations benchmarked:
  - intersect: Find overlapping intervals (GRIT, bedtools, bedops)
  - merge: Combine overlapping intervals (GRIT, bedtools, bedops)
  - coverage: Calculate interval coverage (GRIT, bedtools only)
  - window: Find intervals within window (GRIT, bedtools only)

Examples:
  $0                              # Full benchmark suite
  $0 run 10M                      # Single scale benchmark
  $0 quick                        # Quick sanity check
  $0 plot results/scaling/*/scaling_results.csv

EOF
}

main() {
  local cmd="${1:-all}"
  shift || true

  case "$cmd" in
    all)
      run_all_scales "$SCALES"
      ;;
    run)
      local scale="${1:-1M}"
      run_all_scales "$scale"
      ;;
    quick)
      run_all_scales "100K"
      ;;
    medium)
      run_all_scales "100K 1M 10M"
      ;;
    plot)
      local csv_file="${1:-}"
      if [[ -z "$csv_file" ]]; then
        # Find latest results
        csv_file=$(ls -t "$RESULTS_DIR"/*/scaling_results.csv 2>/dev/null | head -1)
      fi
      if [[ -n "$csv_file" && -f "$csv_file" ]]; then
        local output_dir=$(dirname "$csv_file")
        python3 "$SCRIPTS_DIR/plot_scaling.py" "$csv_file" -o "$output_dir"
      else
        log_error "No results CSV found. Run benchmarks first."
        exit 1
      fi
      ;;
    clean)
      log_warn "This will remove all generated data files in $DATA_DIR"
      read -p "Continue? [y/N] " -n 1 -r
      echo
      if [[ $REPLY =~ ^[Yy]$ ]]; then
        rm -rf "$DATA_DIR"
        log_success "Cleaned data directory"
      fi
      ;;
    help|--help|-h)
      usage
      ;;
    *)
      usage
      exit 1
      ;;
  esac
}

main "$@"
