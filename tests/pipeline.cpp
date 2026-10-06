#include <algorithm>
#include <iostream>
#include <stdexcept>

#include "align/align.h"
#include "input/input.h"

using namespace actoralign;

int main() {
  const auto require = [](bool condition, const char *message) {
    if (!condition)
      throw std::runtime_error(message);
  };

  // Parsing owns the normalized bases and headers, independent of file storage.
  std::string text = "\r\n>first description\r\naCgTuN\nRYSWKMBDHV\n>empty\n>last\nt\n";
  auto parsed = input::parse_fasta(text);
  require(bool(parsed), "valid IUPAC FASTA rejected");
  text.assign(text.size(), 'x');
  require(parsed->size() == 3, "FASTA records lost");
  require(parsed->sequence({0}).size() == 16, "multiline FASTA length");
  require(parsed->sequence({1}).empty(), "empty FASTA record");
  require(parsed->sequence({2})[0].value == iupac_base('T').value, "lowercase normalization");
  require(parsed->sequence({0})[4].value == iupac_base('T').value, "U normalization");
  require(parsed->sequence({0})[5].value == 0, "N scoring convention");
  const auto header = parsed->header({0});
  require(std::string_view(header.data(), header.size()) == "first description",
          "header ownership");
  require(input::parse_fasta("")->size() == 0, "empty input");
  require(!input::parse_fasta("ACGT\n"), "missing header accepted");
  require(!input::parse_fasta(">bad\nACZ\n"), "invalid base accepted");
  require(!input::parse_fasta(std::string_view(">bad\nA\0C", 8)), "embedded NUL accepted");

  SequenceStore queries, targets;
  for (const usize length : {0, 3, 20000, 40000}) {
    queries.bases.resize(queries.bases.size() + length, iupac_base('A'));
    queries.sequence_offsets.push_back(static_cast<u32>(queries.bases.size()));
  }
  for (const usize length : {0, 7, 129, 20000, 33000, 129, 7, 1, 100}) {
    targets.bases.resize(targets.bases.size() + length, iupac_base('A'));
    targets.sequence_offsets.push_back(static_cast<u32>(targets.bases.size()));
  }
  const ScoreScheme scoring{2, -1, -5, -1};
  usize plans = 0;
  for (const auto kernel : {AlignmentKernel::Automatic,
                            AlignmentKernel::Interseq,
                            AlignmentKernel::Striped,
                            AlignmentKernel::Scan,
                            AlignmentKernel::Antidiagonal,
                            AlignmentKernel::Scalar}) {
    for (unsigned mode = 0; mode < 5; ++mode) {
      for (const usize limit : {0, 1, 7, 32}) {
        const AlignConfig config{.mode = AlignmentMode(mode), .kernel = kernel};
        const auto plan = make_batches(queries, targets, scoring, config, limit);
        require(plan.query_offsets.size() == queries.size() + 1, "missing query boundaries");
        require(plan.query_offsets.front() == 0 && plan.query_offsets.back() == plan.batches.size(),
                "incomplete batch range");
        for (usize q = 0; q < queries.size(); ++q) {
          std::vector<unsigned> seen(targets.size());
          for (usize i = plan.query_offsets[q]; i < plan.query_offsets[q + 1]; ++i) {
            const auto &batch = plan.batches[i];
            require(batch.query.value == q, "query range contains another query");
            require(batch.target_begin < batch.target_end, "empty batch");
            require(limit == 0 || batch.target_end - batch.target_begin <= limit,
                    "batch limit ignored");
            const bool narrow =
                score_fits_i16(queries.sequence({u32(q)}).size(),
                               targets.sequence(plan.target_order[batch.target_begin]).size(),
                               scoring,
                               config.mode);
            for (usize j = batch.target_begin; j < batch.target_end; ++j) {
              const auto target = plan.target_order[j];
              ++seen[target.value];
              require(score_fits_i16(queries.sequence({u32(q)}).size(),
                                     targets.sequence(target).size(),
                                     scoring,
                                     config.mode) == narrow,
                      "mixed score widths");
            }
          }
          require(std::all_of(seen.begin(),
                              seen.end(),
                              [](unsigned n) {
                                return n == 1;
                              }),
                  "a requested pair was duplicated or omitted");
        }
        ++plans;
      }
    }
  }
  const auto empty = make_batches(queries, {}, scoring, {}, 0);
  require(empty.batches.empty() && empty.query_offsets.size() == queries.size() + 1,
          "empty targets lost query boundaries");
  const auto no_queries = make_batches({}, targets, scoring, {}, 0);
  require(no_queries.batches.empty() && no_queries.query_offsets == std::vector<usize>{0},
          "empty queries produced work");

  AlignmentResult batches[2];
  batches[0].cigar_ops = {{3, CigarKind::Mismatch}, {2, CigarKind::Match}};
  batches[0].alignments = {{{2}, {.score = 5, .cigar_offset = 0, .cigar_count = 1}},
                           {{0}, {.score = 10, .cigar_offset = 1, .cigar_count = 1}}};
  batches[1].cigar_ops = {{7, CigarKind::Match}, {1, CigarKind::Insertion}};
  batches[1].alignments = {{{1}, {.score = 10, .cigar_offset = 0, .cigar_count = 2}}};
  const auto merged = merge_batches(batches);
  require(merged.alignments.size() == 3 && merged.cigar_ops.size() == 4, "merge lost data");
  const unsigned lengths[] = {2, 7, 3};
  for (usize i = 0; i < 3; ++i) {
    const auto &a = merged.alignments[i];
    require(a.target.value == i, "score/target output order changed");
    require(merged.cigar_ops[a.alignment.cigar_offset].length == lengths[i],
            "CIGAR offset corrupted");
  }
  require(merged.alignments[1].alignment.cigar_count == 2, "multi-op CIGAR truncated");
  require(batches[0].alignments.empty() && batches[1].cigar_ops.empty(), "batch storage retained");
  require(merge_batches({}).alignments.empty(), "empty merge produced an alignment");
  std::cout << plans << " batch plans and parser/merge checks passed\n";
}
