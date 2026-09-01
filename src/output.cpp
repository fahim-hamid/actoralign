#include "output.h"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <iostream>
#include <limits>
#include <memory>
#include <ostream>
#include <span>
#include <string>
#include <unordered_set>
#include <vector>

namespace actoralign {
namespace {

constexpr std::string_view kBlastFields =
    "qseqid sseqid pident length mismatch gapopen qstart qend sstart send score";

struct AlignmentStats {
  u32 matches = 0;
  u32 mismatches = 0;
  u32 gap_opens = 0;
  u32 length = 0;
  u32 edits = 0;
};

struct HtsFileDeleter {
  void operator()(samFile *file) const noexcept {
    if (file != nullptr) {
      sam_close(file);
    }
  }
};

struct SamHeaderDeleter {
  void operator()(sam_hdr_t *header) const noexcept {
    sam_hdr_destroy(header);
  }
};

struct BamRecordDeleter {
  void operator()(bam1_t *record) const noexcept {
    bam_destroy1(record);
  }
};

using HtsFile = std::unique_ptr<samFile, HtsFileDeleter>;
using SamHeader = std::unique_ptr<sam_hdr_t, SamHeaderDeleter>;
using BamRecord = std::unique_ptr<bam1_t, BamRecordDeleter>;

[[nodiscard]] std::string sequence_name(const SequenceStore &store,
                                        SequenceId id,
                                        std::string_view fallback) {
  const std::span<const char> header = store.header(id);
  usize length = 0;
  while (length < header.size() && !std::isspace(static_cast<unsigned char>(header[length]))) {
    ++length;
  }
  if (length != 0) {
    return std::string(header.data(), length);
  }
  return std::string(fallback) + std::to_string(id.value);
}

[[nodiscard]] std::string sam_name(std::string name) {
  for (char &character : name) {
    const unsigned char value = static_cast<unsigned char>(character);
    if (!std::isalnum(value) && character != '.' && character != '_' && character != '-' &&
        character != ':' && character != '|') {
      character = '_';
    }
  }
  if (name.empty() || name.front() == '*' || name.front() == '=') {
    name.insert(name.begin(), '_');
  }
  return name;
}

[[nodiscard]] bool valid_sam_reference_name(std::string_view name) {
  if (name.empty()) {
    return false;
  }
  const unsigned char first = static_cast<unsigned char>(name.front());
  if (first < '!' || first > '~' || first == ')' || first == '*' || first == '=') {
    return false;
  }
  return std::all_of(name.begin() + 1, name.end(), [](unsigned char value) {
    return value >= '!' && value <= '~';
  });
}

[[nodiscard]] char base_character(Base base) {
  constexpr char kBases[] = {'A', 'C', 'G', 'T'};
  AA_CHECK(base.value < std::size(kBases), "invalid encoded DNA base");
  return kBases[base.value];
}

[[nodiscard]] std::expected<OutputFormat, std::string> resolve_format(const OutputConfig &config) {
  if (config.format != OutputFormat::Automatic) {
    return config.format;
  }
  if (config.path == "-") {
    return std::unexpected("--output-format is required when writing to standard output");
  }

  std::string extension = std::filesystem::path(config.path).extension().string();
  std::transform(extension.begin(), extension.end(), extension.begin(), [](unsigned char value) {
    return static_cast<char>(std::tolower(value));
  });
  if (extension == ".sam") {
    return OutputFormat::Sam;
  }
  if (extension == ".bam") {
    return OutputFormat::Bam;
  }
  if (extension == ".cram") {
    return OutputFormat::Cram;
  }
  if (extension == ".tsv" || extension == ".blast6") {
    return OutputFormat::Blast6;
  }
  if (extension == ".blast7") {
    return OutputFormat::Blast7;
  }
  return std::unexpected("unable to infer output format from path: " + config.path);
}

[[nodiscard]] std::expected<std::span<const CigarOp>, std::string> cigar_for(
    const AlignResult &result, const Alignment &alignment) {
  if (alignment.cigar_offset > result.cigar_ops.size() ||
      alignment.cigar_count > result.cigar_ops.size() - alignment.cigar_offset) {
    return std::unexpected("alignment CIGAR range is out of bounds");
  }
  return std::span<const CigarOp>(result.cigar_ops)
      .subspan(alignment.cigar_offset, alignment.cigar_count);
}

[[nodiscard]] std::expected<AlignmentStats, std::string> alignment_stats(
    const Alignment &alignment, std::span<const CigarOp> cigar) {
  AlignmentStats stats;
  u64 query_bases = 0;
  u64 target_bases = 0;

  for (const CigarOp op : cigar) {
    if (op.length == 0) {
      return std::unexpected("alignment CIGAR contains a zero-length operation");
    }
    stats.length = checked_cast<u32>(checked_add(stats.length, op.length));
    switch (op.kind) {
    case CigarKind::Match:
      stats.matches = checked_cast<u32>(checked_add(stats.matches, op.length));
      query_bases += op.length;
      target_bases += op.length;
      break;
    case CigarKind::Mismatch:
      stats.mismatches = checked_cast<u32>(checked_add(stats.mismatches, op.length));
      stats.edits = checked_cast<u32>(checked_add(stats.edits, op.length));
      query_bases += op.length;
      target_bases += op.length;
      break;
    case CigarKind::Insertion:
      ++stats.gap_opens;
      stats.edits = checked_cast<u32>(checked_add(stats.edits, op.length));
      query_bases += op.length;
      break;
    case CigarKind::Deletion:
      ++stats.gap_opens;
      stats.edits = checked_cast<u32>(checked_add(stats.edits, op.length));
      target_bases += op.length;
      break;
    }
  }

  if (alignment.query_end < alignment.query_begin ||
      alignment.target_end < alignment.target_begin ||
      query_bases != alignment.query_end - alignment.query_begin ||
      target_bases != alignment.target_end - alignment.target_begin) {
    return std::unexpected("alignment CIGAR does not match its coordinates");
  }
  return stats;
}

[[nodiscard]] std::vector<usize> output_order(const AlignResult &result) {
  std::vector<usize> order(result.pairs.size());
  for (usize index = 0; index < order.size(); ++index) {
    order[index] = index;
  }
  std::sort(order.begin(), order.end(), [&](usize lhs_index, usize rhs_index) {
    const AlignedPair &lhs = result.pairs[lhs_index];
    const AlignedPair &rhs = result.pairs[rhs_index];
    if (lhs.pair.query.value != rhs.pair.query.value) {
      return lhs.pair.query.value < rhs.pair.query.value;
    }
    if (lhs.alignment.score != rhs.alignment.score) {
      return lhs.alignment.score > rhs.alignment.score;
    }
    if (lhs.pair.target.value != rhs.pair.target.value) {
      return lhs.pair.target.value < rhs.pair.target.value;
    }
    if (lhs.alignment.target_begin != rhs.alignment.target_begin) {
      return lhs.alignment.target_begin < rhs.alignment.target_begin;
    }
    if (lhs.alignment.target_end != rhs.alignment.target_end) {
      return lhs.alignment.target_end < rhs.alignment.target_end;
    }
    if (lhs.alignment.query_begin != rhs.alignment.query_begin) {
      return lhs.alignment.query_begin < rhs.alignment.query_begin;
    }
    if (lhs.alignment.query_end != rhs.alignment.query_end) {
      return lhs.alignment.query_end < rhs.alignment.query_end;
    }
    return lhs_index < rhs_index;
  });
  return order;
}

[[nodiscard]] std::expected<void, std::string> write_blast_record(std::ostream &output,
                                                                  const SequenceStore &queries,
                                                                  const SequenceStore &targets,
                                                                  const AlignResult &result,
                                                                  const AlignedPair &pair) {
  if (pair.pair.query.value >= queries.size() || pair.pair.target.value >= targets.size()) {
    return std::unexpected("alignment contains an out-of-bounds sequence id");
  }
  if (pair.alignment.query_end > queries.sequence(pair.pair.query).size() ||
      pair.alignment.target_end > targets.sequence(pair.pair.target).size()) {
    return std::unexpected("alignment contains an out-of-bounds coordinate");
  }
  const auto cigar = cigar_for(result, pair.alignment);
  if (!cigar) {
    return std::unexpected(cigar.error());
  }
  const auto stats = alignment_stats(pair.alignment, *cigar);
  if (!stats) {
    return std::unexpected(stats.error());
  }
  const double identity =
      stats->length == 0 ? 0.0 : 100.0 * stats->matches / static_cast<double>(stats->length);

  output << sequence_name(queries, pair.pair.query, "query_") << '\t'
         << sequence_name(targets, pair.pair.target, "target_") << '\t';
  const std::ios::fmtflags flags = output.flags();
  const std::streamsize precision = output.precision();
  output.setf(std::ios::fixed, std::ios::floatfield);
  output.precision(3);
  output << identity;
  output.flags(flags);
  output.precision(precision);
  output << '\t' << stats->length << '\t' << stats->mismatches << '\t' << stats->gap_opens << '\t'
         << pair.alignment.query_begin + 1 << '\t' << pair.alignment.query_end << '\t'
         << pair.alignment.target_begin + 1 << '\t' << pair.alignment.target_end << '\t'
         << pair.alignment.score << '\n';
  if (!output) {
    return std::unexpected("unable to write BLAST output");
  }
  return {};
}

[[nodiscard]] std::expected<void, std::string> write_blast(const OutputConfig &config,
                                                           OutputFormat format,
                                                           const SequenceStore &queries,
                                                           const SequenceStore &targets,
                                                           const AlignResult &result) {
  std::ofstream file;
  std::ostream *output = &std::cout;
  if (config.path != "-") {
    file.open(config.path, std::ios::binary);
    if (!file) {
      return std::unexpected("unable to open output file: " + config.path);
    }
    output = &file;
  }

  const std::vector<usize> order = output_order(result);
  if (format == OutputFormat::Blast6) {
    for (const usize index : order) {
      if (auto written = write_blast_record(*output, queries, targets, result, result.pairs[index]);
          !written) {
        return written;
      }
    }
  } else {
    usize cursor = 0;
    *output << "# actoralign\n";
    for (usize query = 0; query < queries.size(); ++query) {
      const usize begin = cursor;
      while (cursor < order.size() && result.pairs[order[cursor]].pair.query.value == query) {
        ++cursor;
      }
      *output << "# Query: "
              << sequence_name(queries, SequenceId{checked_cast<u32>(query)}, "query_") << '\n'
              << "# Fields: " << kBlastFields << '\n'
              << "# " << cursor - begin << " hits found\n";
      for (usize index = begin; index < cursor; ++index) {
        if (auto written =
                write_blast_record(*output, queries, targets, result, result.pairs[order[index]]);
            !written) {
          return written;
        }
      }
    }
    *output << "# BLAST processed " << queries.size() << " queries\n";
  }

  output->flush();
  if (!*output) {
    return std::unexpected("unable to finish output file: " + config.path);
  }
  return {};
}

[[nodiscard]] std::expected<std::vector<u32>, std::string> sam_cigar(
    SequenceView query, const Alignment &alignment, std::span<const CigarOp> cigar) {
  if (alignment.query_end > query.size()) {
    return std::unexpected("alignment query coordinate is out of bounds");
  }

  std::vector<u32> encoded;
  encoded.reserve(cigar.size() + 2);
  const auto push = [&](u32 length, u32 kind) -> std::expected<void, std::string> {
    constexpr u32 kMaximumCigarLength = (u32{1} << 28) - 1;
    if (length > kMaximumCigarLength) {
      return std::unexpected("CIGAR operation is too long for BAM encoding");
    }
    if (length != 0) {
      encoded.push_back(bam_cigar_gen(length, kind));
    }
    return {};
  };

  if (auto result = push(alignment.query_begin, BAM_CSOFT_CLIP); !result) {
    return std::unexpected(result.error());
  }
  for (const CigarOp op : cigar) {
    u32 kind = 0;
    switch (op.kind) {
    case CigarKind::Match:
      kind = BAM_CEQUAL;
      break;
    case CigarKind::Mismatch:
      kind = BAM_CDIFF;
      break;
    case CigarKind::Insertion:
      kind = BAM_CINS;
      break;
    case CigarKind::Deletion:
      kind = BAM_CDEL;
      break;
    }
    if (auto result = push(op.length, kind); !result) {
      return std::unexpected(result.error());
    }
  }
  if (auto result = push(checked_cast<u32>(query.size() - alignment.query_end), BAM_CSOFT_CLIP);
      !result) {
    return std::unexpected(result.error());
  }
  return encoded;
}

[[nodiscard]] std::expected<void, std::string> write_hts(const OutputConfig &config,
                                                         OutputFormat format,
                                                         const SequenceStore &queries,
                                                         const SequenceStore &targets,
                                                         std::string_view target_fasta_path,
                                                         const AlignResult &result) {
  const char *mode = format == OutputFormat::Sam ? "w" : format == OutputFormat::Bam ? "wb" : "wc";
  const std::string reference_path(target_fasta_path);
  if (format == OutputFormat::Cram) {
    std::error_code error;
    const bool has_index = std::filesystem::exists(reference_path + ".fai", error);
    if (error || !has_index) {
      return std::unexpected("CRAM output requires an indexed target FASTA: " + reference_path +
                             ".fai");
    }
  }

  HtsFile file(sam_open(config.path.c_str(), mode));
  if (!file) {
    return std::unexpected("unable to open output file: " + config.path);
  }
  if (format == OutputFormat::Cram) {
    if (hts_set_fai_filename(file.get(), reference_path.c_str()) < 0) {
      return std::unexpected("unable to use target FASTA as CRAM reference: " + reference_path);
    }
  }

  SamHeader header(sam_hdr_init());
  if (!header || sam_hdr_add_line(header.get(), "HD", "VN", "1.6", "SO", "unsorted", nullptr) < 0) {
    return std::unexpected("unable to create SAM header");
  }

  std::unordered_set<std::string> target_names;
  for (usize target = 0; target < targets.size(); ++target) {
    const SequenceId id{checked_cast<u32>(target)};
    const std::string name = sequence_name(targets, id, "target_");
    if (!valid_sam_reference_name(name)) {
      return std::unexpected("invalid SAM target name: " + name);
    }
    if (!target_names.insert(name).second) {
      return std::unexpected("duplicate target name in SAM header: " + name);
    }
    const std::string length = std::to_string(targets.sequence(id).size());
    if (sam_hdr_add_line(header.get(), "SQ", "SN", name.c_str(), "LN", length.c_str(), nullptr) <
        0) {
      return std::unexpected("unable to add target to SAM header: " + name);
    }
  }
  if (sam_hdr_add_line(header.get(), "PG", "ID", "actoralign", "PN", "actoralign", nullptr) < 0) {
    return std::unexpected("unable to add program to SAM header");
  }
  if (sam_hdr_write(file.get(), header.get()) < 0) {
    return std::unexpected("unable to write SAM header");
  }

  BamRecord record(bam_init1());
  if (!record) {
    return std::unexpected("unable to allocate SAM record");
  }
  const std::vector<usize> order = output_order(result);
  u32 previous_query = std::numeric_limits<u32>::max();
  for (const usize index : order) {
    const AlignedPair &pair = result.pairs[index];
    if (pair.pair.query.value >= queries.size() || pair.pair.target.value >= targets.size()) {
      return std::unexpected("alignment contains an out-of-bounds sequence id");
    }
    const SequenceView query = queries.sequence(pair.pair.query);
    if (pair.alignment.query_end > query.size() ||
        pair.alignment.target_end > targets.sequence(pair.pair.target).size()) {
      return std::unexpected("alignment contains an out-of-bounds coordinate");
    }
    const auto cigar = cigar_for(result, pair.alignment);
    if (!cigar) {
      return std::unexpected(cigar.error());
    }
    const auto stats = alignment_stats(pair.alignment, *cigar);
    if (!stats) {
      return std::unexpected(stats.error());
    }
    const auto encoded_cigar = sam_cigar(query, pair.alignment, *cigar);
    if (!encoded_cigar) {
      return std::unexpected(encoded_cigar.error());
    }

    const bool primary = pair.pair.query.value != previous_query;
    previous_query = pair.pair.query.value;
    const u16 flag = primary ? 0 : BAM_FSECONDARY;
    const std::string query_name = sam_name(sequence_name(queries, pair.pair.query, "query_"));
    std::string sequence;
    sequence.reserve(query.size());
    for (const Base base : query) {
      sequence.push_back(base_character(base));
    }

    if (bam_set1(record.get(),
                 query_name.size(),
                 query_name.c_str(),
                 flag,
                 checked_cast<i32>(pair.pair.target.value),
                 pair.alignment.target_begin,
                 255,
                 encoded_cigar->size(),
                 encoded_cigar->data(),
                 -1,
                 -1,
                 0,
                 sequence.size(),
                 sequence.data(),
                 nullptr,
                 0) < 0) {
      return std::unexpected("unable to construct SAM record for query: " + query_name);
    }
    if (bam_aux_update_int(record.get(), "AS", pair.alignment.score) < 0 ||
        bam_aux_update_int(record.get(), "NM", stats->edits) < 0) {
      return std::unexpected("unable to add SAM tags for query: " + query_name);
    }
    if (sam_write1(file.get(), header.get(), record.get()) < 0) {
      return std::unexpected("unable to write SAM record for query: " + query_name);
    }
  }

  samFile *raw_file = file.release();
  if (sam_close(raw_file) < 0) {
    return std::unexpected("unable to finish output file: " + config.path);
  }
  return {};
}

} // namespace

std::expected<void, std::string> write_output(const OutputConfig &config,
                                              const SequenceStore &queries,
                                              const SequenceStore &targets,
                                              std::string_view target_fasta_path,
                                              const AlignResult &result) {
  if (config.path.empty()) {
    return std::unexpected("output path must not be empty");
  }
  const auto format = resolve_format(config);
  if (!format) {
    return std::unexpected(format.error());
  }

  switch (*format) {
  case OutputFormat::Blast6:
  case OutputFormat::Blast7:
    return write_blast(config, *format, queries, targets, result);
  case OutputFormat::Sam:
  case OutputFormat::Bam:
  case OutputFormat::Cram:
    return write_hts(config, *format, queries, targets, target_fasta_path, result);
  case OutputFormat::Automatic:
    break;
  }
  AA_UNREACHABLE("invalid output format");
}

} // namespace actoralign
