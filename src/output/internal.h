#pragma once

#include <expected>
#include <fstream>
#include <htslib/sam.h>
#include <memory>
#include <ostream>
#include <span>
#include <string>
#include <vector>

#include "output/output.h"

namespace actoralign::output {

struct AlignmentStats {
  u64 matches = 0;
  u64 mismatches = 0;
  u64 gap_opens = 0;
  u64 query_gap_opens = 0;
  u64 target_gap_opens = 0;
  u64 query_gap_bases = 0;
  u64 target_gap_bases = 0;
  u64 length = 0;
  u64 edits = 0;
};

struct AlignedText {
  std::string query;
  std::string target;
  std::string middle;
};

struct AlignmentBlock {
  u32 size;
  u32 query_begin;
  u32 target_begin;
};

struct TextFile {
  std::ofstream file;
  std::string path;
  bool standard_output = false;
};

struct BlastWriter {
  TextFile output;
  Format format;
  usize line_width;
  usize queries_written = 0;
  bool first_query = true;
};

struct EmbossWriter {
  TextFile output;
  usize line_width;
};

struct ExonerateWriter {
  TextFile output;
  Format format;
};

struct PafWriter {
  TextFile output;
};

struct PslWriter {
  TextFile output;
};

struct SamFileDeleter {
  void operator()(samFile *file) const noexcept;
};

struct SamHeaderDeleter {
  void operator()(sam_hdr_t *header) const noexcept;
};

struct BamRecordDeleter {
  void operator()(bam1_t *record) const noexcept;
};

struct SamWriter {
  std::unique_ptr<samFile, SamFileDeleter> file;
  std::unique_ptr<sam_hdr_t, SamHeaderDeleter> header;
  std::unique_ptr<bam1_t, BamRecordDeleter> record;
  std::string path;
};

[[nodiscard]] std::expected<TextFile, std::string> open_text_file(std::string path);
[[nodiscard]] std::ostream &text_stream(TextFile &file) noexcept;
[[nodiscard]] std::expected<void, std::string> finish_text_file(TextFile &file);
[[nodiscard]] std::string sequence_name(const SequenceStore &store,
                                        SequenceId id,
                                        std::string_view fallback);
[[nodiscard]] std::string sequence_description(const SequenceStore &store,
                                               SequenceId id,
                                               std::string_view fallback);
[[nodiscard]] char base_character(Base base);
[[nodiscard]] std::span<const CigarOp> cigar_for(const AlignmentResult &result,
                                                 const Alignment &alignment);
[[nodiscard]] AlignmentStats alignment_stats(const Alignment &alignment,
                                             std::span<const CigarOp> cigar);
[[nodiscard]] AlignedText aligned_text(SequenceView query,
                                       SequenceView target,
                                       const Alignment &alignment,
                                       std::span<const CigarOp> cigar);
[[nodiscard]] std::vector<AlignmentBlock> alignment_blocks(const Alignment &alignment,
                                                           std::span<const CigarOp> cigar);
[[nodiscard]] std::string cigar_text(std::span<const CigarOp> cigar, bool extended = true);

[[nodiscard]] std::expected<BlastWriter, std::string> open_blast(const Config &,
                                                                 Format,
                                                                 const Context &);
[[nodiscard]] std::expected<void, std::string> write(BlastWriter &,
                                                     const Context &,
                                                     SequenceId,
                                                     const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> finish(BlastWriter &);

[[nodiscard]] std::expected<EmbossWriter, std::string> open_emboss(const Config &);
[[nodiscard]] std::expected<void, std::string> write(EmbossWriter &,
                                                     const Context &,
                                                     SequenceId,
                                                     const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> finish(EmbossWriter &);

[[nodiscard]] std::expected<ExonerateWriter, std::string> open_exonerate(const Config &, Format);
[[nodiscard]] std::expected<void, std::string> write(ExonerateWriter &,
                                                     const Context &,
                                                     SequenceId,
                                                     const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> finish(ExonerateWriter &);

[[nodiscard]] std::expected<PafWriter, std::string> open_paf(const Config &);
[[nodiscard]] std::string encode_paf(const Context &, SequenceId, const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> write(PafWriter &, std::string_view);
[[nodiscard]] std::expected<void, std::string> write(PafWriter &,
                                                     const Context &,
                                                     SequenceId,
                                                     const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> finish(PafWriter &);

[[nodiscard]] std::expected<PslWriter, std::string> open_psl(const Config &);
[[nodiscard]] std::expected<void, std::string> write(PslWriter &,
                                                     const Context &,
                                                     SequenceId,
                                                     const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> finish(PslWriter &);

[[nodiscard]] std::expected<SamWriter, std::string> open_sam(const Config &,
                                                             Format,
                                                             const Context &);
[[nodiscard]] std::expected<void, std::string> write(SamWriter &,
                                                     const Context &,
                                                     SequenceId,
                                                     const AlignmentResult &);
[[nodiscard]] std::expected<void, std::string> finish(SamWriter &);

} // namespace actoralign::output
