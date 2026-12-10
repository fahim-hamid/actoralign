#pragma once

#include <algorithm>
#include <charconv>
#include <filesystem>
#include <format>
#include <map>
#include <ranges>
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

// A case is named by its fields joined with '/'; a name that does not parse is fatal.
inline std::vector<std::string> case_fields(const std::string &name, usize least, usize most) {
  std::vector<std::string> fields;
  for (const auto part : std::views::split(name, '/'))
    fields.emplace_back(part.begin(), part.end());
  if (fields.size() < least || fields.size() > most)
    fatal("case {} has {} fields, expected {} to {}", name, fields.size(), least, most);
  return fields;
}

template <typename Named, usize N>
const Named &case_named(const Named (&table)[N], std::string_view kind, std::string_view name) {
  std::string known;
  for (const Named &entry : table) {
    if (name == entry.name)
      return entry;
    known += std::format(" {}", entry.name);
  }
  fatal("unknown {} {}; one of{}", kind, name, known);
}

// "batch16" with prefix "batch" is 16.
inline usize case_number(std::string_view field, std::string_view prefix) {
  usize value = 0;
  const std::string_view digits = field.substr(std::min(prefix.size(), field.size()));
  const auto parsed = std::from_chars(digits.data(), digits.data() + digits.size(), value);
  if (!field.starts_with(prefix) || digits.empty() || parsed.ec != std::errc{} ||
      parsed.ptr != digits.data() + digits.size())
    fatal("expected {}N, got {}", prefix, field);
  return value;
}

// Loads `<name>_query.fasta` and `<name>_target.fasta` from the directory once per name.
inline const Dataset &dataset_get(std::map<std::string, Dataset> *loaded,
                                  const std::filesystem::path &directory,
                                  const std::string &name) {
  const auto found = loaded->find(name);
  if (found != loaded->end())
    return found->second;
  return loaded
      ->emplace(name,
                Dataset{name,
                        fasta_load((directory / (name + "_query.fasta")).string()),
                        fasta_load((directory / (name + "_target.fasta")).string())})
      .first->second;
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

// Every "--name=value" of argv, removed from it, in order.
inline std::vector<std::string> option_take_all(int *argc, char **argv, std::string_view name) {
  std::vector<std::string> values;
  for (std::string value; !(value = option_take(argc, argv, name, "")).empty();)
    values.push_back(value);
  return values;
}

} // namespace actoralign
