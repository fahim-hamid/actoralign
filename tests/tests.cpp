#include <algorithm>
#include <iostream>
#include <random>
#include <string>

#include "align.h"

using namespace actoralign;

static usize failures = 0;

static void expect(bool condition, std::string_view what) {
  if (!condition && failures++ < 30)
    std::cout << "failure: " << what << '\n';
}

static std::vector<Base> random_seq(std::mt19937 &rng,
                                    usize length,
                                    std::string_view alphabet = "") {
  std::vector<Base> bases(length);
  for (Base &base : bases)
    base.value =
        alphabet.empty()
            ? rng() % 15
            : base_from_char(static_cast<unsigned char>(alphabet[rng() % alphabet.size()])).value;
  return bases;
}

static std::vector<Base> repeated(char character, usize length) {
  return std::vector<Base>(length, base_from_char(static_cast<unsigned char>(character)));
}

static SeqStore store_of(std::initializer_list<usize> lengths) {
  SeqStore store;
  for (const usize length : lengths) {
    store.bases.resize(store.bases.size() + length, base_from_char('A'));
    store.seq_offsets.push_back(static_cast<u32>(store.bases.size()));
    store.header_offsets.push_back(0);
  }
  return store;
}

// ---------------------------------------------------------------------------
// Kernels against the scalar oracle

constexpr Scoring SCHEMES[] = {{2, -3, -5, -1},
                               {2, -3, -2, -2},
                               {1, -1, -1, -1},
                               {5, -4, -8, -6},
                               {2, -1, -3, -3},
                               {127, -128, -126, -1},
                               {127, -128, -125, -1},
                               {127, -128, -2, -2}};
constexpr usize SMALL_SCHEMES = 5;

// `planned` cases go through score_batch, which picks the width itself and in local mode
// tries bytes first; the others pin the width through score_batch_as.
struct KernelCase {
  const char *name;
  Kernel kernel;
  bool narrow;
  bool planned;
};

constexpr KernelCase KERNELS[] = {{"striped8", Kernel::Striped, true, true},
                                  {"striped16", Kernel::Striped, true, false},
                                  {"striped32", Kernel::Striped, false, false},
                                  {"scan16", Kernel::Scan, true, false},
                                  {"scan32", Kernel::Scan, false, false},
                                  {"anti16", Kernel::Antidiagonal, true, false},
                                  {"anti32", Kernel::Antidiagonal, false, false},
                                  {"inter8", Kernel::Interseq, true, true},
                                  {"inter16", Kernel::Interseq, true, false},
                                  {"inter32", Kernel::Interseq, false, false},
                                  {"automatic", Kernel::Automatic, false, true}};

static usize comparisons = 0;

// Kernels check each other across layouts at 32 bits: interseq is the reference for striped,
// striped for the rest.
static void check_kernels(Arena *arena, Seq query, Seqs targets, usize scheme, Mode mode) {
  std::vector<AlignScore> expected(targets.size()), actual(targets.size());
  for (const auto &[name, kernel, narrow, planned] : KERNELS) {
    const Kernel reference = kernel == Kernel::Striped ? Kernel::Interseq : Kernel::Striped;
    score_batch_as(reference, false, query, targets, SCHEMES[scheme], mode, arena, expected);
    if (planned)
      score_batch(kernel, query, targets, SCHEMES[scheme], mode, arena, actual);
    else
      score_batch_as(kernel, narrow, query, targets, SCHEMES[scheme], mode, arena, actual);
    for (usize target = 0; target < targets.size(); ++target) {
      ++comparisons;
      const AlignScore a = actual[target];
      const AlignScore e = expected[target];
      const bool same =
          a.score == e.score && a.query_end == e.query_end && a.target_end == e.target_end;
      if (!same)
        expect(
            false,
            std::format("kernel={} scheme={} mode={} lengths={},{} expected={},{},{} got={},{},{}",
                        name,
                        scheme,
                        unsigned(mode),
                        query.size(),
                        targets[target].size(),
                        e.score,
                        e.query_end,
                        e.target_end,
                        a.score,
                        a.query_end,
                        a.target_end));
    }
  }
}

static void test_kernels() {
  Arena arena;
  std::mt19937 rng(42);
  for (usize scheme = 0; scheme < SMALL_SCHEMES; ++scheme)
    for (unsigned trial = 0; trial < 180; ++trial) {
      const usize length = trial >= 175 ? 1023 + trial - 175 : 1 + rng() % 100;
      const auto query = random_seq(rng, length);
      std::vector<std::vector<Base>> storage;
      for (unsigned index = 0; index < 5; ++index)
        storage.push_back(random_seq(rng, 1 + rng() % 90));
      const std::vector<Seq> targets(storage.begin(), storage.end());
      for (unsigned mode = 0; mode < 5; ++mode)
        check_kernels(&arena, query, targets, scheme, Mode(mode));
    }

  auto long_seq = repeated('N', 65540);
  std::fill(long_seq.end() - 5, long_seq.end(), base_from_char('A'));
  const auto short_seq = repeated('A', 5);
  const Seq short_target[] = {short_seq};
  const Seq long_target[] = {long_seq};
  check_kernels(&arena, long_seq, short_target, 0, Mode::Local);
  check_kernels(&arena, short_seq, long_target, 0, Mode::Local);

  const Base lazy_query[] = {base_from_char('T'), base_from_char('A'), base_from_char('A')};
  const Base lazy_target[] = {base_from_char('T')};
  const Seq lazy_targets[] = {lazy_target};
  check_kernels(&arena, lazy_query, lazy_targets, 1, Mode::Global);

  for (const usize length : {65535, 65536, 65537, 131072, 131073}) {
    auto sequence = repeated('N', length);
    std::fill(sequence.end() - 8, sequence.end(), base_from_char('A'));
    std::vector<Seq> batch(batch_width(true), sequence);
    check_kernels(&arena, short_seq, batch, 0, Mode::Local);
    batch.front() = Seq(sequence).first(length - 4);
    batch.back() = Seq(sequence).first(1);
    check_kernels(&arena, short_seq, batch, 1, Mode::Local);
  }

  auto saturated_query = repeated('A', 260);
  saturated_query[129] = base_from_char('C');
  const auto saturated_target = repeated('A', 259);
  std::vector<Seq> saturation(batch_width(true), saturated_target);
  check_kernels(&arena, saturated_query, saturation, SMALL_SCHEMES, Mode::Local);
  check_kernels(&arena, saturated_query, saturation, SMALL_SCHEMES + 1, Mode::Local);
  const auto exact = repeated('A', 300);
  saturation.assign(batch_width(true), exact);
  check_kernels(&arena, exact, saturation, SMALL_SCHEMES + 2, Mode::Local);
  for (const usize length : {258, 516, 517, 771}) {
    const auto sequence = repeated('A', length);
    const Seq batch[] = {sequence, Seq(sequence).first(length / 2), Seq(sequence).first(1)};
    for (usize scheme = SMALL_SCHEMES; scheme < std::size(SCHEMES); ++scheme)
      check_kernels(&arena, sequence, batch, scheme, Mode::Local);
  }

  const auto dense_query = random_seq(rng, 700);
  std::vector<std::vector<Base>> mixed_storage;
  for (const usize length : {900, 3, 700, 1, 450, 64, 64, 2000, 17, 5, 5, 5, 5, 5, 5, 5, 5, 5})
    mixed_storage.push_back(random_seq(rng, length));
  const std::vector<Seq> mixed(mixed_storage.begin(), mixed_storage.end());
  for (usize scheme = 0; scheme < SMALL_SCHEMES; ++scheme)
    for (unsigned mode = 0; mode < 5; ++mode)
      check_kernels(&arena, dense_query, mixed, scheme, Mode(mode));
  std::cout << "kernels: " << comparisons << " comparisons\n";
}

// ---------------------------------------------------------------------------
// Traceback re-scored against the endpoint

static std::string random_text(std::mt19937 &rng, usize length, std::string_view alphabet) {
  std::string text(length, 'A');
  for (char &c : text)
    c = alphabet[rng() % alphabet.size()];
  return text;
}

static std::string mutate(std::mt19937 &rng, const std::string &source, bool structural) {
  std::string result;
  for (usize index = 0; index < source.size();) {
    const unsigned roll = rng() % 100;
    if (roll < 6)
      result.push_back(random_text(rng, 1, "ACGT")[0]), ++index;
    else if (roll < 7)
      index += 1 + rng() % 4;
    else if (roll < 8)
      result += random_text(rng, 1 + rng() % 4, "ACGT");
    else
      result.push_back(source[index++]);
  }
  if (structural && result.size() > 400) {
    result.insert(result.size() / 3, random_text(rng, 150, "ACGT"));
    result.erase(result.size() * 2 / 3, 120);
  }
  return result;
}

static bool mode_allows(Mode mode, const Alignment &a, usize query_len, usize target_len) {
  const bool qs = a.query_begin == 0, ts = a.target_begin == 0;
  const bool qe = a.query_end == query_len, te = a.target_end == target_len;
  switch (mode) {
  case Mode::Local:
    return true;
  case Mode::Global:
    return qs && ts && qe && te;
  case Mode::QueryFixed:
    return qs && qe;
  case Mode::TargetFixed:
    return ts && te;
  case Mode::Overlap:
    return (qs || ts) && (qe || te);
  }
  return false;
}

static void test_traceback() {
  std::mt19937 rng(7);
  Arena arena;
  usize checked = 0;
  for (unsigned trial = 0; trial < 600; ++trial) {
    const bool structural = trial % 5 == 0;
    const std::string source =
        random_text(rng, structural ? 300 + rng() % 500 : 1 + rng() % 120, "ACGT");
    const std::string query_text = trial % 7 == 3
                                       ? random_text(rng, 1 + rng() % 90, "ACGTRYSWKMBDHVN")
                                       : mutate(rng, source, false);
    const std::string target_text = trial % 11 == 5 ? random_text(rng, 1 + rng() % 200, "ACGTN")
                                                    : mutate(rng, source, structural);
    if (query_text.empty() || target_text.empty())
      continue;
    std::vector<Base> query, target;
    for (const char c : query_text)
      query.push_back(base_from_char(static_cast<unsigned char>(c)));
    for (const char c : target_text)
      target.push_back(base_from_char(static_cast<unsigned char>(c)));
    for (usize scheme = 0; scheme < 4; ++scheme)
      for (unsigned mode_index = 0; mode_index < 5; ++mode_index) {
        const auto mode = Mode(mode_index);
        const Scoring scoring = SCHEMES[scheme];
        AlignScore endpoint{};
        const Seq targets[] = {target};
        score_batch_as(
            Kernel::Striped, false, query, targets, scoring, mode, &arena, std::span(&endpoint, 1));
        if (endpoint.query_end == 0 || endpoint.target_end == 0)
          continue;
        Cigar cigar;
        const Alignment a = traceback(query, target, endpoint, scoring, mode, &arena, cigar);
        ++checked;
        i64 score = 0;
        usize q = a.query_begin, t = a.target_begin;
        for (const CigarOp op : cigar) {
          if (op.kind == CigarKind::Insertion || op.kind == CigarKind::Deletion) {
            score += scoring.gap_open + static_cast<i64>(op.length - 1) * scoring.gap_extend;
            (op.kind == CigarKind::Insertion ? q : t) += op.length;
            continue;
          }
          for (u32 step = 0; step < op.length; ++step, ++q, ++t) {
            score += base_compatible(query[q], target[t]) ? scoring.match : scoring.mismatch;
            if ((op.kind == CigarKind::Match) != base_identical(query[q], target[t]))
              score = std::numeric_limits<i64>::min() / 2;
          }
        }
        const std::string label = std::format(
            "scheme={} mode={} lengths={},{}", scheme, mode_index, query.size(), target.size());
        expect(a.query_end == endpoint.query_end && a.target_end == endpoint.target_end,
               "traceback endpoint moved " + label);
        expect(q == a.query_end && t == a.target_end, "traceback cigar span " + label);
        expect(score == endpoint.score, "traceback cigar score " + label);
        expect(mode_allows(mode, a, query.size(), target.size()),
               "traceback mode boundary " + label);
      }
  }
  std::cout << "traceback: " << checked << " alignments\n";
}

// ---------------------------------------------------------------------------
// Parsing, scoring validation, batch plans, merging

static void test_parsing() {
  SeqStore store;
  std::string error;
  std::string text = "\r\n>first description\r\naCgTuN\nRYSWKMBDHV\n>last\nt\n";
  expect(fasta_parse(text, store, error), "valid IUPAC FASTA rejected");
  text.assign(text.size(), 'x');
  expect(seq_count(store) == 2, "FASTA records lost");
  expect(seq_get(store, {0}).size() == 16, "multiline FASTA length");
  expect(seq_get(store, {1})[0].value == base_from_char('T').value, "lowercase normalization");
  expect(seq_get(store, {0})[4].value == base_from_char('T').value, "U normalization");
  expect(seq_get(store, {0})[5].value == 0, "N scoring convention");
  expect(seq_header(store, {0}) == "first description", "header ownership");
  expect(seq_name(store, {0}, "query_") == "first", "sequence name");
  expect(seq_name(store, {1}, "query_") == "last", "sequence name without description");
  for (const auto &[input, label] : {std::pair{"", "empty input"},
                                     std::pair{">only header\n", "empty sequence"},
                                     std::pair{">a\nAC\n>b\n>c\nAC\n", "empty middle sequence"},
                                     std::pair{"ACGT\n", "missing header"},
                                     std::pair{">bad\nACZ\n", "invalid base"}})
    expect(!fasta_parse(input, store, error), std::string(label) + " accepted");
  expect(!fasta_parse(std::string_view(">bad\nA\0C", 8), store, error), "embedded NUL accepted");
  expect(!fasta_parse(">long\n" + std::string(MAX_SEQ_LEN + 1, 'A') + "\n", store, error),
         "oversize sequence accepted");
  expect(fasta_parse(">long\n" + std::string(MAX_SEQ_LEN, 'A') + "\n", store, error),
         "largest sequence rejected");

  expect(scoring_validate({2, -1, -2, -2}) == nullptr, "linear scheme rejected");
  expect(scoring_validate({2, -1, -5, -1}) == nullptr, "affine scheme rejected");
  expect(scoring_validate({0, -1, -2, -2}) != nullptr, "zero match accepted");
  expect(scoring_validate({2, 0, -2, -2}) != nullptr, "zero mismatch accepted");
  expect(scoring_validate({2, -1, 0, 0}) != nullptr, "free gaps accepted");
  expect(scoring_validate({2, -1, -1, -5}) != nullptr, "open above extend accepted");
}

static void test_plans() {
  const SeqStore queries = store_of({3, 20000, 40000});
  const SeqStore targets = store_of({7, 129, 20000, 33000, 129, 7, 1, 100});
  const Scoring scoring{2, -1, -5, -1};
  usize plans = 0;
  for (const Kernel kernel :
       {Kernel::Automatic, Kernel::Interseq, Kernel::Striped, Kernel::Scan, Kernel::Antidiagonal})
    for (unsigned mode = 0; mode < 5; ++mode)
      for (const usize limit : {0, 1, 7, 32}) {
        const BatchPlan plan = batch_plan_make(
            queries, targets, scoring, {.mode = Mode(mode), .kernel = kernel, .max_batch = limit});
        expect(plan.query_offsets.size() == seq_count(queries) + 1, "missing query boundaries");
        expect(plan.query_offsets.front() == 0 && plan.query_offsets.back() == plan.batches.size(),
               "incomplete batch range");
        for (usize q = 0; q < seq_count(queries); ++q) {
          std::vector<unsigned> seen(seq_count(targets));
          for (usize i = plan.query_offsets[q]; i < plan.query_offsets[q + 1]; ++i) {
            const Batch &batch = plan.batches[i];
            expect(batch.query.value == q, "query range contains another query");
            expect(batch.begin < batch.end, "empty batch");
            expect(limit == 0 || batch.end - batch.begin <= limit, "batch limit ignored");
            for (usize j = batch.begin; j < batch.end; ++j)
              ++seen[plan.order[j].value];
          }
          expect(std::ranges::all_of(seen,
                                     [](unsigned n) {
                                       return n == 1;
                                     }),
                 "pair duplicated or omitted");
        }
        ++plans;
      }

  AlignResult results[2];
  results[0].cigar = {{3, CigarKind::Mismatch}, {2, CigarKind::Match}};
  results[0].hits = {{{2}, {.score = 5, .cigar_offset = 0, .cigar_count = 1}},
                     {{0}, {.score = 10, .cigar_offset = 1, .cigar_count = 1}}};
  results[1].cigar = {{7, CigarKind::Match}, {1, CigarKind::Insertion}};
  results[1].hits = {{{1}, {.score = 10, .cigar_offset = 0, .cigar_count = 2}}};
  const AlignResult merged = batch_merge(results);
  expect(merged.hits.size() == 3 && merged.cigar.size() == 4, "merge lost data");
  const unsigned lengths[] = {2, 7, 3};
  for (usize i = 0; i < 3; ++i) {
    expect(merged.hits[i].target.value == i, "score/target output order changed");
    expect(merged.cigar[merged.hits[i].alignment.cigar_offset].length == lengths[i],
           "CIGAR offset corrupted");
  }
  expect(merged.hits[1].alignment.cigar_count == 2, "multi-op CIGAR truncated");
  expect(results[0].hits.empty() && results[1].cigar.empty(), "batch storage retained");
  std::cout << "plans: " << plans << " batch plans\n";
}

int main() {
  test_parsing();
  test_plans();
  test_traceback();
  test_kernels();
  std::cout << (failures == 0 ? "all tests passed\n" : std::format("{} failures\n", failures));
  return failures == 0 ? 0 : 1;
}
