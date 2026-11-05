#pragma once

#include <algorithm>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

#include "align.h"

namespace actoralign {

struct Dataset {
  std::string name;
  SeqStore queries;
  SeqStore targets;
};

struct NamedKernel {
  const char *name;
  Kernel kernel;
};

struct NamedMode {
  const char *name;
  Mode mode;
};

struct NamedScoring {
  const char *name;
  Scoring scoring;
};

// A competitor library exposed as one more kernel. `score` fills one i32 score per target.
struct LibKernel {
  const char *name;
  u32 modes;
  bool linear;
  bool affine;
  void (*score)(Seq query, Seqs targets, Scoring scoring, Mode mode, std::vector<i32> *scores);
};

inline const NamedKernel KERNELS[] = {{"striped", Kernel::Striped},
                                      {"scan", Kernel::Scan},
                                      {"antidiagonal", Kernel::Antidiagonal},
                                      {"interseq", Kernel::Interseq},
                                      {"automatic", Kernel::Automatic}};
inline const NamedMode MODES[] = {{"local", Mode::Local},
                                  {"global", Mode::Global},
                                  {"overlap", Mode::Overlap},
                                  {"query-fixed", Mode::QueryFixed},
                                  {"target-fixed", Mode::TargetFixed}};
inline const NamedScoring GAPS[] = {{"linear", {2, -1, -2, -2}}, {"affine", {2, -1, -5, -1}}};
// Low-scoring schemes (`--scoring=low`): random sequences stay in the logarithmic phase, so
// local scores of long random pairs fit a byte and the byte pass runs to the end.
inline const NamedScoring GAPS_LOW[] = {{"linear", {1, -3, -5, -5}}, {"affine", {1, -3, -5, -2}}};

inline u32 mode_bit(Mode mode) {
  return 1U << static_cast<u32>(mode);
}

inline bool scoring_linear(Scoring scoring) {
  return scoring.gap_open == scoring.gap_extend;
}

std::vector<LibKernel> lib_kernels();

inline std::vector<Dataset> dataset_discover(const std::filesystem::path &directory) {
  std::vector<std::filesystem::path> files;
  for (const auto &entry : std::filesystem::directory_iterator(directory))
    if (entry.path().extension() == ".fasta")
      files.push_back(entry.path());
  std::ranges::sort(files);
  std::vector<Dataset> datasets;
  for (const auto &path : files) {
    const std::string stem = path.stem().string();
    if (stem.ends_with("_target"))
      continue;
    if (!stem.ends_with("_query")) {
      datasets.push_back({stem, fasta_load(path.string()), fasta_load(path.string())});
      continue;
    }
    const std::string name = stem.substr(0, stem.size() - 6);
    datasets.push_back({name,
                        fasta_load(path.string()),
                        fasta_load((directory / (name + "_target.fasta")).string())});
  }
  return datasets;
}

inline u64 dataset_cells(const Dataset &dataset) {
  return static_cast<u64>(dataset.queries.bases.size()) * dataset.targets.bases.size();
}

inline std::vector<Seq> dataset_targets(const Dataset &dataset) {
  std::vector<Seq> targets;
  for (usize index = 0; index < seq_count(dataset.targets); ++index)
    targets.push_back(seq_get(dataset.targets, SeqId{static_cast<u32>(index)}));
  return targets;
}

// Removes "--name=value" from argv and returns the value, or fallback when absent.
inline std::string option_take(int *argc,
                               char **argv,
                               std::string_view name,
                               std::string fallback) {
  for (int index = 1; index < *argc; ++index) {
    const std::string_view argument = argv[index];
    if (!argument.starts_with(name) || argument.size() <= name.size() ||
        argument[name.size()] != '=')
      continue;
    std::string value(argument.substr(name.size() + 1));
    for (int shift = index; shift + 1 < *argc; ++shift)
      argv[shift] = argv[shift + 1];
    --*argc;
    return value;
  }
  return fallback;
}

} // namespace actoralign
