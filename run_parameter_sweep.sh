#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT_ROOT"

# Edit this list to define the simulations you want to run.
# Each item is one run. Use spaces between key=value pairs.
RUNS=(
  "beam_energy=1.0e7 beam_energy_error=0.01 beam_radius=2 target_radius=5 target_length=10 interval_length=10 particles_per_second=1.0e2 mpi=4"
  "beam_energy=1.2e7 beam_energy_error=0.01 beam_radius=2 target_radius=7.5 target_length=20 interval_length=10 particles_per_second=1.0e2 mpi=4"
)

RUN_START="${RUN_START:-1}"
DATE_TAG="$(date +%d%m%y)"
RESULTS_DIR="${RESULTS_DIR:-$PROJECT_ROOT/results}"

mkdir -p "$RESULTS_DIR"

next_run_dir() {
  local run_number="$1"
  local candidate

  while true; do
    candidate="$RESULTS_DIR/run_${run_number}_${DATE_TAG}"
    if [[ ! -e "$candidate" ]]; then
      printf '%s\n' "$candidate"
      return
    fi
    run_number=$((run_number + 1))
  done
}

value_for() {
  local key="$1"
  local default_value="$2"
  local token

  for token in "${PARAMS[@]}"; do
    if [[ "$token" == "$key="* ]]; then
      printf '%s\n' "${token#*=}"
      return
    fi
  done
  printf '%s\n' "$default_value"
}

clean_previous_outputs() {
  rm -f To_delete_later criticality_of_process decay_data Iteration_data log output.txt
  rm -f "$RESULTS_DIR"/neutron_counter
  rm -f "$RESULTS_DIR"/mean_free_path
  rm -f "$RESULTS_DIR"/extracted_energies
  rm -f "$RESULTS_DIR"/Interval_Variation
  rm -f "$RESULTS_DIR"/production_rate_data
  rm -f "$RESULTS_DIR"/output.txt
  rm -f "$RESULTS_DIR"/log
  rm -rf "$RESULTS_DIR"/Positions
}

collect_if_exists() {
  local destination="$1"
  shift

  local path
  for path in "$@"; do
    if [[ -e "$path" ]]; then
      mv "$path" "$destination/"
    fi
  done
}

write_readme() {
  local run_dir="$1"
  local run_number="$2"
  local status="$3"
  local started_at="$4"
  local finished_at="$5"

  {
    printf '# Run %s - %s\n\n' "$run_number" "$DATE_TAG"
    printf 'Status: %s\n' "$status"
    printf 'Started at: %s\n' "$started_at"
    printf 'Finished at: %s\n\n' "$finished_at"
    printf '## Parameters\n\n'
    printf 'Beam energy (eV): %s\n' "$BEAM_ENERGY"
    printf 'Beam energy relative error: %s\n' "$BEAM_ENERGY_ERROR"
    printf 'Beam radius (cm): %s\n' "$BEAM_RADIUS"
    printf 'Target radius (cm): %s\n' "$TARGET_RADIUS"
    printf 'Target length (cm): %s\n' "$TARGET_LENGTH"
    printf 'Target shape: %s\n' "$TARGET_SHAPE"
    printf 'Interval length: %s\n' "$INTERVAL_LENGTH"
    printf 'Particles per second: %s\n' "$PARTICLES_PER_SECOND"
    printf 'Particle flux per cm2 per s: %s\n' "$PARTICLE_FLUX"
    printf 'MPI processes: %s\n\n' "$MPI_PROCESSES"
    printf '## Input state before run\n\n'
    sed 's/^/    /' "$run_dir/input_initial.txt"
    printf '\n## Input state after run\n\n'
    if [[ -f "$run_dir/input_final.txt" ]]; then
      sed 's/^/    /' "$run_dir/input_final.txt"
    else
      printf '    input.txt was not produced.\n'
    fi
    printf '\n## Collected files\n\n'
    find "$run_dir" -mindepth 1 -maxdepth 2 -type f \
      | sed "s#^$run_dir/##" \
      | sort \
      | sed 's/^/- /'
  } > "$run_dir/README.md"
}

echo "Building simulation executables..."
/opt/homebrew/bin/cmake --build build/ --config Debug --target all -j "${BUILD_JOBS:-14}"

run_number="$RUN_START"
for run_definition in "${RUNS[@]}"; do
  read -r -a PARAMS <<< "$run_definition"

  BEAM_ENERGY="$(value_for beam_energy 1.0e7)"
  BEAM_ENERGY_ERROR="$(value_for beam_energy_error 0.01)"
  BEAM_RADIUS="$(value_for beam_radius 10)"
  TARGET_RADIUS="$(value_for target_radius 30)"
  TARGET_LENGTH="$(value_for target_length 20)"
  TARGET_SHAPE="$(value_for target_shape 1)"
  INTERVAL_LENGTH="$(value_for interval_length 10)"
  PARTICLES_PER_SECOND="$(value_for particles_per_second "")"
  PARTICLE_FLUX="$(value_for particle_flux 1.0e6)"
  MPI_PROCESSES="$(value_for mpi 4)"

  run_dir="$(next_run_dir "$run_number")"
  run_number="$((run_number + 1))"
  mkdir -p "$run_dir"

  if [[ -f original_input.txt ]]; then
    cp original_input.txt input.txt
  fi
  cp input.txt "$run_dir/input_initial.txt"

  clean_previous_outputs

  export NT_BEAM_ENERGY_EV="$BEAM_ENERGY"
  export NT_BEAM_ENERGY_ERROR_FRACTION="$BEAM_ENERGY_ERROR"
  export NT_BEAM_RADIUS_CM="$BEAM_RADIUS"
  export NT_TARGET_RADIUS_CM="$TARGET_RADIUS"
  export NT_TARGET_LENGTH_CM="$TARGET_LENGTH"
  export NT_TARGET_SHAPE="$TARGET_SHAPE"
  export NT_INTERVAL_LENGTH="$INTERVAL_LENGTH"
  export NT_PARTICLE_FLUX_PER_CM2_S="$PARTICLE_FLUX"
  if [[ -n "$PARTICLES_PER_SECOND" ]]; then
    export NT_PARTICLES_PER_SECOND="$PARTICLES_PER_SECOND"
  else
    unset NT_PARTICLES_PER_SECOND
  fi

  run_marker="$run_dir/.run_started_marker"
  touch "$run_marker"
  started_at="$(date '+%Y-%m-%d %H:%M:%S %Z')"
  status="completed"
  {
    echo "Run directory: $run_dir"
    echo "Running MyProject with $MPI_PROCESSES MPI processes..."
    mpirun -n "$MPI_PROCESSES" ./build/MyProject
    echo "Running MyProject2 with $MPI_PROCESSES MPI processes..."
    mpirun -n "$MPI_PROCESSES" ./build/MyProject2
  } > "$run_dir/stdout.log" 2> "$run_dir/stderr.log" || status="failed"
  finished_at="$(date '+%Y-%m-%d %H:%M:%S %Z')"

  cp input.txt "$run_dir/input_final.txt"
  collect_if_exists "$run_dir" \
    To_delete_later \
    criticality_of_process \
    decay_data \
    Iteration_data \
    log \
    output.txt \
    "$RESULTS_DIR"/Positions \
    "$RESULTS_DIR"/neutron_counter \
    "$RESULTS_DIR"/mean_free_path \
    "$RESULTS_DIR"/extracted_energies \
    "$RESULTS_DIR"/Interval_Variation \
    "$RESULTS_DIR"/production_rate_data \
    "$RESULTS_DIR"/output.txt \
    "$RESULTS_DIR"/log

  while IFS= read -r file; do
    mv "$file" "$run_dir/"
  done < <(find "$RESULTS_DIR" -maxdepth 1 -type f -newer "$run_marker" \( -name '*.txt' -o -name '*.dat' -o -name '*.data' -o -name '*.csv' \))

  rm -f "$run_marker"

  write_readme "$run_dir" "$((run_number - 1))" "$status" "$started_at" "$finished_at"
  echo "Saved run $((run_number - 1)) in $run_dir"

  if [[ "$status" != "completed" ]]; then
    echo "Run $((run_number - 1)) failed. See $run_dir/stderr.log" >&2
    exit 1
  fi
done

if [[ -f original_input.txt ]]; then
  cp original_input.txt input.txt
fi
