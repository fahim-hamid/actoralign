#include <cctype>
#include <filesystem>
#include <limits>
#include <unordered_set>

#include "output/internal.h"

namespace actoralign::output {
namespace {

std::string sam_name(std::string name) {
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

std::vector<u32> encoded_cigar(SequenceView query,
                               const Alignment &alignment,
                               std::span<const CigarOp> cigar) {
  std::vector<u32> encoded;
  encoded.reserve(cigar.size() + 2);
  const auto push = [&](u32 length, u32 kind) {
    constexpr u32 kMaximumLength = (u32{1} << 28) - 1;
    while (length > kMaximumLength) {
      encoded.push_back(bam_cigar_gen(kMaximumLength, kind));
      length -= kMaximumLength;
    }
    if (length != 0) {
      encoded.push_back(bam_cigar_gen(length, kind));
    }
  };
  push(alignment.query_begin, BAM_CSOFT_CLIP);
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
    push(op.length, kind);
  }
  push(static_cast<u32>(query.size() - alignment.query_end), BAM_CSOFT_CLIP);
  return encoded;
}

} // namespace

void SamFileDeleter::operator()(samFile *file) const noexcept {
  sam_close(file);
}

void SamHeaderDeleter::operator()(sam_hdr_t *header) const noexcept {
  sam_hdr_destroy(header);
}

void BamRecordDeleter::operator()(bam1_t *record) const noexcept {
  bam_destroy1(record);
}

std::expected<SamWriter, std::string> open_sam(const Config &config,
                                               Format format,
                                               const Context &context) {
  if (context.targets.size() > static_cast<usize>(std::numeric_limits<i32>::max())) {
    return std::unexpected("SAM output cannot represent more than 2147483647 targets");
  }
  const char *mode = format == Format::Sam ? "w" : format == Format::Bam ? "wb" : "wc";
  if (format == Format::Cram) {
    std::error_code error;
    if (!std::filesystem::exists(context.target_fasta_path + ".fai", error) || error) {
      return std::unexpected(
          "CRAM output requires an indexed target FASTA: " + context.target_fasta_path + ".fai");
    }
  }

  SamWriter writer;
  writer.path = config.path;
  writer.file.reset(sam_open(config.path.c_str(), mode));
  if (writer.file == nullptr) {
    return std::unexpected("unable to open output file: " + config.path);
  }
  if (format == Format::Cram &&
      hts_set_fai_filename(writer.file.get(), context.target_fasta_path.c_str()) < 0) {
    return std::unexpected("unable to use target FASTA as CRAM reference: " +
                           context.target_fasta_path);
  }
  writer.header.reset(sam_hdr_init());
  if (writer.header == nullptr ||
      sam_hdr_add_line(writer.header.get(), "HD", "VN", "1.6", "SO", "unsorted", nullptr) < 0) {
    return std::unexpected("unable to create SAM header");
  }

  std::unordered_set<std::string> names;
  for (usize index = 0; index < context.targets.size(); ++index) {
    const SequenceId id{static_cast<u32>(index)};
    const std::string base_name = sam_name(sequence_name(context.targets, id, "target_"));
    std::string name = base_name;
    usize suffix = 2;
    while (!names.insert(name).second) {
      name = base_name + '_' + std::to_string(suffix++);
    }
    const std::string length = std::to_string(context.targets.sequence(id).size());
    if (sam_hdr_add_line(
            writer.header.get(), "SQ", "SN", name.c_str(), "LN", length.c_str(), nullptr) < 0) {
      return std::unexpected("unable to add target to SAM header: " + name);
    }
  }
  if (sam_hdr_add_line(writer.header.get(), "PG", "ID", "actoralign", "PN", "actoralign", nullptr) <
          0 ||
      sam_hdr_write(writer.file.get(), writer.header.get()) < 0) {
    return std::unexpected("unable to write SAM header");
  }
  writer.record.reset(bam_init1());
  if (writer.record == nullptr) {
    return std::unexpected("unable to allocate SAM record");
  }
  return writer;
}

std::expected<void, std::string> write(SamWriter &writer,
                                       const Context &context,
                                       SequenceId query_id,
                                       const AlignmentResult &result) {
  const SequenceView query = context.queries.sequence(query_id);
  std::string sequence;
  sequence.reserve(query.size());
  for (const Base base : query) {
    sequence.push_back(base_character(base));
  }
  const std::string query_name = sam_name(sequence_name(context.queries, query_id, "query_"));

  for (usize index = 0; index < result.alignments.size(); ++index) {
    const TargetAlignment &target = result.alignments[index];
    const auto cigar = cigar_for(result, target.alignment);
    const auto stats = alignment_stats(target.alignment, cigar);
    const auto encoded = encoded_cigar(query, target.alignment, cigar);
    const u16 flag = index == 0 ? 0 : BAM_FSECONDARY;
    if (bam_set1(writer.record.get(),
                 query_name.size(),
                 query_name.c_str(),
                 flag,
                 static_cast<i32>(target.target.value),
                 target.alignment.target_begin,
                 255,
                 encoded.size(),
                 encoded.data(),
                 -1,
                 -1,
                 0,
                 sequence.size(),
                 sequence.data(),
                 nullptr,
                 0) < 0) {
      return std::unexpected("unable to construct SAM record for query: " + query_name);
    }
    if (bam_aux_update_int(writer.record.get(), "AS", target.alignment.score) < 0 ||
        bam_aux_update_int(writer.record.get(), "NM", stats.edits) < 0 ||
        sam_write1(writer.file.get(), writer.header.get(), writer.record.get()) < 0) {
      return std::unexpected("unable to write SAM record for query: " + query_name);
    }
  }
  return {};
}

std::expected<void, std::string> finish(SamWriter &writer) {
  if (writer.file == nullptr) {
    return {};
  }
  samFile *file = writer.file.release();
  if (sam_close(file) < 0) {
    return std::unexpected("unable to finish output file: " + writer.path);
  }
  return {};
}

} // namespace actoralign::output
