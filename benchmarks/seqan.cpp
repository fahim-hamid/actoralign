#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <seqan3/alignment/configuration/align_config_gap_cost_affine.hpp>
#include <seqan3/alignment/configuration/align_config_method.hpp>
#include <seqan3/alignment/configuration/align_config_on_result.hpp>
#include <seqan3/alignment/configuration/align_config_output.hpp>
#include <seqan3/alignment/configuration/align_config_parallel.hpp>
#include <seqan3/alignment/configuration/align_config_scoring_scheme.hpp>
#include <seqan3/alignment/configuration/align_config_vectorised.hpp>
#include <seqan3/alignment/pairwise/align_pairwise.hpp>
#include <seqan3/alignment/scoring/nucleotide_scoring_scheme.hpp>
#include <seqan3/alphabet/nucleotide/dna15.hpp>
#include <seqan3/io/sequence_file/input.hpp>
#include <seqan3/std/charconv>
#include <seqan3/version.hpp>
#include <span>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace {

struct InputTraits : seqan3::sequence_file_input_default_traits_dna {
  using sequence_alphabet = seqan3::dna15;
};

struct Record {
  std::int32_t score;
  std::uint32_t query_begin;
  std::uint32_t query_end;
  std::uint32_t target_begin;
  std::uint32_t target_end;
  std::uint32_t alignment_length;
};

[[noreturn]] void usage() {
  std::cerr << "usage: seqan-bench --query FILE --target FILE --output FILE --threads N [--gap-open O --gap-extend E]\n";
  std::exit(2);
}

std::vector<seqan3::dna15_vector> load(const std::filesystem::path &path) {
  seqan3::sequence_file_input<InputTraits> input{path};
  std::vector<seqan3::dna15_vector> sequences;
  for (auto &record : input) {
    sequences.push_back(std::move(record.sequence()));
  }
  return sequences;
}

} // namespace

int main(int argc, char **argv) {
  if (argc == 2 && std::string_view(argv[1]) == "--version") {
    std::cout << "seqan-bench " << seqan3::seqan3_version_cstring << '\n';
    return 0;
  }

  std::filesystem::path query_path;
  std::filesystem::path target_path;
  std::filesystem::path output_path;
  std::uint32_t threads = 1;
  int gap_open = 0;
  int gap_extend = -2;
  for (int index = 1; index < argc; ++index) {
    const std::string_view option = argv[index];
    if (index + 1 >= argc) {
      usage();
    }
    if (option == "--query") {
      query_path = argv[++index];
    } else if (option == "--target") {
      target_path = argv[++index];
    } else if (option == "--output") {
      output_path = argv[++index];
    } else if (option == "--gap-open") {
      gap_open = std::atoi(argv[++index]);
    } else if (option == "--gap-extend") {
      gap_extend = std::atoi(argv[++index]);
    } else if (option == "--threads") {
      const std::string_view value = argv[++index];
      const auto parsed = std::from_chars(value.data(), value.data() + value.size(), threads);
      if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size() || threads == 0) {
        usage();
      }
    } else {
      usage();
    }
  }
  if (query_path.empty() || target_path.empty() || output_path.empty()) {
    usage();
  }

  auto queries = load(query_path);
  const bool same_input = query_path == target_path;
  auto targets = same_input ? std::vector<seqan3::dna15_vector>{} : load(target_path);
  const auto &target_sequences = same_input ? queries : targets;

  using View = std::span<const seqan3::dna15>;
  std::vector<std::pair<View, View>> pairs;
  pairs.reserve(queries.size() * target_sequences.size());
  for (const auto &query : queries) {
    for (const auto &target : target_sequences) {
      pairs.emplace_back(View(query), View(target));
    }
  }

  std::vector<Record> records(pairs.size());
  std::atomic_size_t next_record = 0;
  auto config =
      seqan3::align_cfg::method_local{} |
      seqan3::align_cfg::scoring_scheme{
          seqan3::nucleotide_scoring_scheme{seqan3::match_score{2}, seqan3::mismatch_score{-1}}} |
      seqan3::align_cfg::gap_cost_affine{seqan3::align_cfg::open_score{gap_open},
                                         seqan3::align_cfg::extension_score{gap_extend}} |
      seqan3::align_cfg::output_score{} | seqan3::align_cfg::output_alignment{} |
      seqan3::align_cfg::output_begin_position{} | seqan3::align_cfg::output_end_position{} |
      seqan3::align_cfg::vectorised{} | seqan3::align_cfg::parallel{threads} |
      seqan3::align_cfg::on_result{[&](auto &&result) {
        const auto &[query, target] = result.alignment();
        records[next_record.fetch_add(1, std::memory_order_relaxed)] = {
            .score = result.score(),
            .query_begin = static_cast<std::uint32_t>(result.sequence1_begin_position()),
            .query_end = static_cast<std::uint32_t>(result.sequence1_end_position()),
            .target_begin = static_cast<std::uint32_t>(result.sequence2_begin_position()),
            .target_end = static_cast<std::uint32_t>(result.sequence2_end_position()),
            .alignment_length = static_cast<std::uint32_t>(query.size() + target.size()),
        };
      }};
  seqan3::align_pairwise(pairs, config);

  std::ofstream output(output_path, std::ios::binary);
  output.write(reinterpret_cast<const char *>(records.data()),
               static_cast<std::streamsize>(records.size() * sizeof(Record)));
  if (!output) {
    std::cerr << "failed to write " << output_path << '\n';
    return 1;
  }
}
