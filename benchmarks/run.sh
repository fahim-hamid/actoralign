#!/bin/sh
# Host side of the paper benchmarks: builds the image of the current commit, runs benchmark.py in
# one long-lived container, and copies the results out. README.md describes the commands.
set -eu
cd "$(dirname "$0")/.."

usage() {
  cat <<'TEXT'
usage: benchmarks/run.sh COMMAND [ARGUMENTS]

  build [--dirty]      build the image of the current commit
  paper [ARGUMENTS]    run `benchmark.py paper ARGUMENTS` in the container and follow its log
                       (experiment ids or names, --quick, --plan, --force, ...)
  status               what is running and its estimate
  fetch                write tables and figures, copy the results to ./benchmark-results/
  stop                 stop whatever runs in the container; measured rows are kept
  shell                a shell in the container
  down                 remove the container (the results volume stays)

environment: BENCH_CPUS (default 0-63),
             ACTORALIGN_COMMIT (default: git HEAD, with -dirty for uncommitted changes)
TEXT
  exit "${1:-0}"
}

fail() {
  echo "run.sh: $*" >&2
  exit 1
}

if [ -z "${ACTORALIGN_COMMIT:-}" ]; then
  ACTORALIGN_COMMIT=$(git rev-parse --short=12 HEAD 2>/dev/null) ||
    fail "not a git checkout; set ACTORALIGN_COMMIT"
  [ -z "$(git status --porcelain --untracked-files=no)" ] || ACTORALIGN_COMMIT="$ACTORALIGN_COMMIT-dirty"
fi
export ACTORALIGN_COMMIT

IMAGE="actoralign-bench:$ACTORALIGN_COMMIT"
NAME="actoralign-bench-$ACTORALIGN_COMMIT"
VOLUME=actoralign-results
CPUS=${BENCH_CPUS:-0-63}
INSIDE=/opt/actoralign
RESULTS="$INSIDE/benchmark-results"
RUNNER="python3 benchmarks/benchmark.py"

# One benchmark at a time on the machine: another container of this family that is measuring
# would share cores, memory bandwidth and turbo headroom with this one.
busy() {
  for container in $(docker ps --format '{{.Names}}' | grep '^actoralign-bench-' || true); do
    if docker exec "$container" pgrep -f 'benchmark.py (paper|kernels|executors)' >/dev/null 2>&1; then
      echo "$container"
      return 0
    fi
  done
  return 1
}

up() {
  docker image inspect "$IMAGE" >/dev/null 2>&1 || fail "no image $IMAGE; run: benchmarks/run.sh build"
  if ! docker container inspect "$NAME" >/dev/null 2>&1; then
    docker create --name "$NAME" --cpuset-cpus "$CPUS" -v "$VOLUME:$RESULTS" \
      --entrypoint sleep "$IMAGE" infinity >/dev/null
  fi
  [ "$(docker container inspect -f '{{.State.Running}}' "$NAME")" = true ] || docker start "$NAME" >/dev/null
}

idle() {
  if running=$(busy); then
    fail "a benchmark is running in $running; wait for it or run: benchmarks/run.sh stop"
  fi
}

command=${1:-}
[ $# -gt 0 ] && shift
case "$command" in
build)
  case "$ACTORALIGN_COMMIT" in
  *-dirty) [ "${1:-}" = --dirty ] || fail "uncommitted changes; commit them or pass --dirty" ;;
  esac
  docker build -f benchmarks/Dockerfile --build-arg "GIT_COMMIT=$ACTORALIGN_COMMIT" -t "$IMAGE" .
  ;;
paper)
  up
  case " $* " in
  *" --plan "*) exec docker exec "$NAME" $RUNNER paper "$@" ;;
  esac
  idle
  log="$RESULTS/logs/paper-$(date +%Y%m%dT%H%M%S).log"
  docker exec "$NAME" mkdir -p "$RESULTS/logs"
  docker exec -d "$NAME" sh -c "echo \$\$ > $RESULTS/logs/paper.pid; exec $RUNNER paper $* > $log 2>&1"
  echo "log: $NAME:$log (Ctrl-C stops following, not the run)"
  sleep 2
  docker exec "$NAME" sh -c "tail -n +1 -f --pid=\$(cat $RESULTS/logs/paper.pid) $log"
  ;;
status)
  up
  if running=$(busy); then echo "running in $running"; else echo "nothing is running"; fi
  docker exec "$NAME" $RUNNER status "$@" || true
  ;;
fetch)
  up
  for directory in $(docker exec "$NAME" sh -c "cd $RESULTS && ls -d */ 2>/dev/null | grep -v '^logs/' | tr -d /"); do
    docker exec "$NAME" $RUNNER tables --results "$RESULTS/$directory" >/dev/null
    docker exec "$NAME" python3 benchmarks/plots.py --results "$RESULTS/$directory"
  done
  mkdir -p benchmark-results
  docker cp "$NAME:$RESULTS/." benchmark-results/
  echo "results in $(pwd)/benchmark-results"
  ;;
stop)
  up
  docker restart -t 5 "$NAME" >/dev/null
  echo "stopped; rows measured so far are in the volume $VOLUME"
  ;;
shell)
  up
  exec docker exec -it "$NAME" bash
  ;;
down)
  docker rm -f "$NAME" >/dev/null 2>&1 || true
  echo "removed $NAME; results stay in the volume $VOLUME"
  ;;
-h | --help | help | "") usage ;;
*) usage 1 ;;
esac
