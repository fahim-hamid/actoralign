#include "out.h"

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <unordered_set>
#include <utility>

namespace actoralign {

constexpr usize LINE_WIDTH = 60;

template <typename... Args>
static void append(std::string &out, std::format_string<Args...> format, Args &&...args) {
  out += std::format(format, std::forward<Args>(args)...);
}

// ---------------------------------------------------------------------------
// Alignment derived data

struct Stats {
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

struct Block {
  u32 size;
  u32 query_begin;
  u32 target_begin;
};

static std::span<const CigarOp> cigar_of(const AlignResult &result, const Alignment &alignment) {
  return std::span<const CigarOp>(result.cigar)
      .subspan(alignment.cigar_offset, alignment.cigar_count);
}

static Stats stats_of(std::span<const CigarOp> cigar) {
  Stats stats;
  for (const CigarOp op : cigar) {
    stats.length += op.length;
    switch (op.kind) {
    case CigarKind::Match:
      stats.matches += op.length;
      break;
    case CigarKind::Mismatch:
      stats.mismatches += op.length;
      stats.edits += op.length;
      break;
    case CigarKind::Insertion:
      ++stats.gap_opens;
      ++stats.target_gap_opens;
      stats.target_gap_bases += op.length;
      stats.edits += op.length;
      break;
    case CigarKind::Deletion:
      ++stats.gap_opens;
      ++stats.query_gap_opens;
      stats.query_gap_bases += op.length;
      stats.edits += op.length;
      break;
    }
  }
  return stats;
}

static u64 gap_bases(const Stats &stats) {
  return stats.query_gap_bases + stats.target_gap_bases;
}

static double percent(u64 part, u64 whole) {
  return whole == 0 ? 0.0 : 100.0 * static_cast<double>(part) / static_cast<double>(whole);
}

static AlignedText text_of(Seq query,
                           Seq target,
                           const Alignment &alignment,
                           std::span<const CigarOp> cigar) {
  AlignedText text;
  usize query_position = alignment.query_begin;
  usize target_position = alignment.target_begin;
  for (const CigarOp op : cigar) {
    const bool uses_query = op.kind != CigarKind::Deletion;
    const bool uses_target = op.kind != CigarKind::Insertion;
    const char middle = op.kind == CigarKind::Match ? '|' : ' ';
    for (u32 index = 0; index < op.length; ++index) {
      text.query.push_back(uses_query ? base_to_char(query[query_position++]) : '-');
      text.target.push_back(uses_target ? base_to_char(target[target_position++]) : '-');
      text.middle.push_back(middle);
    }
  }
  return text;
}

static std::vector<Block> blocks_of(const Alignment &alignment, std::span<const CigarOp> cigar) {
  std::vector<Block> blocks;
  u32 query_position = alignment.query_begin;
  u32 target_position = alignment.target_begin;
  for (const CigarOp op : cigar) {
    const bool aligned = op.kind == CigarKind::Match || op.kind == CigarKind::Mismatch;
    const bool extends = aligned && !blocks.empty() &&
                         blocks.back().query_begin + blocks.back().size == query_position &&
                         blocks.back().target_begin + blocks.back().size == target_position;
    if (extends)
      blocks.back().size += op.length;
    else if (aligned)
      blocks.push_back({op.length, query_position, target_position});
    query_position += op.kind == CigarKind::Deletion ? 0 : op.length;
    target_position += op.kind == CigarKind::Insertion ? 0 : op.length;
  }
  return blocks;
}

static std::string cigar_text(std::span<const CigarOp> cigar) {
  constexpr char SYMBOLS[] = {'=', 'X', 'I', 'D'};
  std::string text;
  for (const CigarOp op : cigar)
    append(text, "{}{}", op.length, SYMBOLS[static_cast<usize>(op.kind)]);
  return text;
}

static usize consumed(std::string_view line) {
  return static_cast<usize>(std::ranges::count_if(line, [](char c) {
    return c != '-';
  }));
}

static void append_wrapped(std::string &out,
                           const AlignedText &text,
                           const Alignment &alignment,
                           std::string_view query_label,
                           std::string_view target_label) {
  usize query_position = alignment.query_begin;
  usize target_position = alignment.target_begin;
  const std::string indent(query_label.size() + 9, ' ');
  for (usize offset = 0; offset < text.query.size(); offset += LINE_WIDTH) {
    const usize width = std::min(LINE_WIDTH, text.query.size() - offset);
    const std::string_view query_line(text.query.data() + offset, width);
    const std::string_view target_line(text.target.data() + offset, width);
    const std::string_view middle_line(text.middle.data() + offset, width);
    const usize query_start = query_position + 1;
    const usize target_start = target_position + 1;
    query_position += consumed(query_line);
    target_position += consumed(target_line);
    append(out,
           "{}{:>8} {} {}\n{}{}\n{}{:>8} {} {}\n\n",
           query_label,
           query_start,
           query_line,
           query_position,
           indent,
           middle_line,
           target_label,
           target_start,
           target_line,
           target_position);
  }
}

// ---------------------------------------------------------------------------
// Formats

static std::string encode_paf(const OutContext &ctx, SeqId query, const AlignResult &result) {
  std::string out;
  for (const Hit &hit : result.hits) {
    const Alignment &a = hit.alignment;
    const auto cigar = cigar_of(result, a);
    const Stats stats = stats_of(cigar);
    append(out,
           "{}\t{}\t{}\t{}\t+\t{}\t{}\t{}\t{}\t{}\t{}\t255\tAS:i:{}\tNM:i:{}\tcg:Z:{}\n",
           ctx.query_names[query.value],
           seq_get(ctx.queries, query).size(),
           a.query_begin,
           a.query_end,
           ctx.target_names[hit.target.value],
           seq_get(ctx.targets, hit.target).size(),
           a.target_begin,
           a.target_end,
           stats.matches,
           stats.length,
           a.score,
           stats.edits,
           cigar_text(cigar));
  }
  return out;
}

static std::string encode_psl(const OutContext &ctx, SeqId query, const AlignResult &result) {
  std::string out;
  for (const Hit &hit : result.hits) {
    const Alignment &a = hit.alignment;
    const auto cigar = cigar_of(result, a);
    const Stats stats = stats_of(cigar);
    const std::vector<Block> blocks = blocks_of(a, cigar);
    append(out,
           "{}\t{}\t0\t0\t{}\t{}\t{}\t{}\t+\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
           stats.matches,
           stats.mismatches,
           stats.target_gap_opens,
           stats.target_gap_bases,
           stats.query_gap_opens,
           stats.query_gap_bases,
           ctx.query_names[query.value],
           seq_get(ctx.queries, query).size(),
           a.query_begin,
           a.query_end,
           ctx.target_names[hit.target.value],
           seq_get(ctx.targets, hit.target).size(),
           a.target_begin,
           a.target_end,
           blocks.size());
    for (const Block &block : blocks)
      append(out, "{},", block.size);
    out.push_back('\t');
    for (const Block &block : blocks)
      append(out, "{},", block.query_begin);
    out.push_back('\t');
    for (const Block &block : blocks)
      append(out, "{},", block.target_begin);
    out.push_back('\n');
  }
  return out;
}

static std::string encode_exonerate(Format format,
                                    const OutContext &ctx,
                                    SeqId query,
                                    const AlignResult &result) {
  const bool vulgar = format == Format::ExonerateVulgar;
  std::string out;
  for (const Hit &hit : result.hits) {
    const Alignment &a = hit.alignment;
    append(out,
           "{}: {} {} {} + {} {} {} + {}",
           vulgar ? "vulgar" : "cigar",
           ctx.query_names[query.value],
           a.query_begin,
           a.query_end,
           ctx.target_names[hit.target.value],
           a.target_begin,
           a.target_end,
           a.score);
    for (const CigarOp op : cigar_of(result, a)) {
      const bool insertion = op.kind == CigarKind::Insertion;
      const bool deletion = op.kind == CigarKind::Deletion;
      if (!vulgar)
        append(out, " {} {}", insertion ? 'I' : deletion ? 'D' : 'M', op.length);
      else if (insertion)
        append(out, " G {} 0", op.length);
      else if (deletion)
        append(out, " G 0 {}", op.length);
      else
        append(out, " M {} {}", op.length, op.length);
    }
    out.push_back('\n');
  }
  return out;
}

static std::string encode_emboss(const OutContext &ctx, SeqId query, const AlignResult &result) {
  std::string out;
  const std::string &query_name = ctx.query_names[query.value];
  for (const Hit &hit : result.hits) {
    const Alignment &a = hit.alignment;
    const auto cigar = cigar_of(result, a);
    const Stats stats = stats_of(cigar);
    const std::string &target_name = ctx.target_names[hit.target.value];
    append(out,
           "########################################\n# Program: actoralign\n"
           "# Aligned_sequences: 2\n# 1: {}\n# 2: {}\n# Matrix: DNA\n# Gap_penalty: {}\n"
           "# Extend_penalty: {}\n# Length: {}\n# Identity: {}/{} ({:.1f}%)\n"
           "# Gaps: {}/{} ({:.1f}%)\n# Score: {}\n"
           "########################################\n\n",
           query_name,
           target_name,
           -ctx.scoring.gap_open,
           -ctx.scoring.gap_extend,
           stats.length,
           stats.matches,
           stats.length,
           percent(stats.matches, stats.length),
           gap_bases(stats),
           stats.length,
           percent(gap_bases(stats), stats.length),
           a.score);
    const usize label = std::max<usize>(16, std::max(query_name.size(), target_name.size()));
    append_wrapped(out,
                   text_of(seq_get(ctx.queries, query), seq_get(ctx.targets, hit.target), a, cigar),
                   a,
                   std::format("{:<{}}", query_name, label),
                   std::format("{:<{}}", target_name, label));
    out += "#---------------------------------------\n";
  }
  return out;
}

static std::string sam_name(std::string name) {
  for (char &c : name) {
    const bool ok = std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '.' || c == '_' ||
                    c == '-' || c == ':' || c == '|';
    if (!ok)
      c = '_';
  }
  if (name.empty() || name.front() == '*' || name.front() == '=')
    name.insert(name.begin(), '_');
  return name;
}

static std::string sam_header(const OutContext &ctx) {
  std::string out = "@HD\tVN:1.6\tSO:unsorted\n";
  for (usize index = 0; index < ctx.target_names.size(); ++index)
    append(out,
           "@SQ\tSN:{}\tLN:{}\n",
           ctx.target_names[index],
           seq_get(ctx.targets, SeqId{static_cast<u32>(index)}).size());
  return out + "@PG\tID:actoralign\tPN:actoralign\n";
}

static std::string encode_sam(const OutContext &ctx, SeqId query, const AlignResult &result) {
  std::string out;
  const Seq sequence = seq_get(ctx.queries, query);
  std::string bases;
  for (const Base base : sequence)
    bases.push_back(base_to_char(base));
  for (usize index = 0; index < result.hits.size(); ++index) {
    const Hit &hit = result.hits[index];
    const Alignment &a = hit.alignment;
    const auto cigar = cigar_of(result, a);
    std::string field;
    if (a.query_begin != 0)
      append(field, "{}S", a.query_begin);
    field += cigar_text(cigar);
    if (a.query_end != sequence.size())
      append(field, "{}S", sequence.size() - a.query_end);
    append(out,
           "{}\t{}\t{}\t{}\t255\t{}\t*\t0\t0\t{}\t*\tAS:i:{}\tNM:i:{}\n",
           ctx.query_names[query.value],
           index == 0 ? 0 : 256,
           ctx.target_names[hit.target.value],
           a.target_begin + 1,
           field,
           bases,
           a.score,
           stats_of(cigar).edits);
  }
  return out;
}

static std::string xml_escape(std::string_view text) {
  std::string out;
  for (const char c : text) {
    switch (c) {
    case '&':
      out += "&amp;";
      break;
    case '<':
      out += "&lt;";
      break;
    case '>':
      out += "&gt;";
      break;
    case '"':
      out += "&quot;";
      break;
    case '\'':
      out += "&apos;";
      break;
    default:
      out.push_back(c);
    }
  }
  return out;
}

static std::string json_escape(std::string_view text) {
  std::string out;
  for (const char c : text) {
    const auto value = static_cast<unsigned char>(c);
    if (c == '\\' || c == '"')
      out.push_back('\\');
    if (c == '\n')
      out += "\\n";
    else if (c == '\r')
      out += "\\r";
    else if (c == '\t')
      out += "\\t";
    else if (value < 0x20)
      append(out, "\\u{:04x}", value);
    else
      out.push_back(c);
  }
  return out;
}

static std::string blast_header(Format format, const OutContext &ctx) {
  if (format == Format::BlastPairwise)
    return "actoralign alignment report\n\n";
  if (format == Format::BlastJson)
    return "{\"BlastOutput2\":[";
  if (format == Format::BlastTabular)
    return {};
  return std::format(
      "<?xml version=\"1.0\"?>\n"
      "<!DOCTYPE BlastOutput PUBLIC \"-//NCBI//NCBI BlastOutput/EN\" "
      "\"https://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd\">\n"
      "<BlastOutput>\n  <BlastOutput_program>blastn</BlastOutput_program>\n"
      "  <BlastOutput_version>actoralign</BlastOutput_version>\n"
      "  <BlastOutput_reference></BlastOutput_reference>\n  <BlastOutput_db>{}</BlastOutput_db>\n"
      "  <BlastOutput_query-ID>{}</BlastOutput_query-ID>\n"
      "  <BlastOutput_query-def>{}</BlastOutput_query-def>\n"
      "  <BlastOutput_query-len>{}</BlastOutput_query-len>\n  <BlastOutput_param><Parameters>\n"
      "    <Parameters_expect>0</Parameters_expect>\n"
      "    <Parameters_sc-match>{}</Parameters_sc-match>\n"
      "    <Parameters_sc-mismatch>{}</Parameters_sc-mismatch>\n"
      "    <Parameters_gap-open>{}</Parameters_gap-open>\n"
      "    <Parameters_gap-extend>{}</Parameters_gap-extend>\n"
      "  </Parameters></BlastOutput_param>\n  <BlastOutput_iterations>\n",
      xml_escape(ctx.target_path),
      xml_escape(ctx.query_names[0]),
      xml_escape(seq_description(ctx.queries, SeqId{0}, "query_")),
      seq_get(ctx.queries, SeqId{0}).size(),
      ctx.scoring.match,
      ctx.scoring.mismatch,
      -ctx.scoring.gap_open,
      -ctx.scoring.gap_extend);
}

static std::string blast_footer(Format format, const OutContext &ctx) {
  if (format == Format::BlastPairwise)
    return std::format("Queries processed: {}\n", seq_count(ctx.queries));
  if (format == Format::BlastXml)
    return "  </BlastOutput_iterations>\n</BlastOutput>\n";
  if (format == Format::BlastJson)
    return "]}\n";
  return {};
}

static std::string encode_blast(Format format,
                                const OutContext &ctx,
                                SeqId query,
                                const AlignResult &result) {
  std::string out;
  const std::string &query_name = ctx.query_names[query.value];
  const std::string description = seq_description(ctx.queries, query, "query_");
  const usize query_len = seq_get(ctx.queries, query).size();
  const Scoring &sc = ctx.scoring;

  if (format == Format::BlastPairwise) {
    append(out, "Query= {}\nLength={}\n\n", description, query_len);
  } else if (format == Format::BlastXml) {
    append(out,
           "    <Iteration>\n      <Iteration_iter-num>{}</Iteration_iter-num>\n"
           "      <Iteration_query-ID>{}</Iteration_query-ID>\n"
           "      <Iteration_query-def>{}</Iteration_query-def>\n"
           "      <Iteration_query-len>{}</Iteration_query-len>\n      <Iteration_hits>\n",
           query.value + 1,
           xml_escape(query_name),
           xml_escape(description),
           query_len);
  } else if (format == Format::BlastJson) {
    append(out,
           "{}{{\"report\":{{\"program\":\"blastn\",\"version\":\"actoralign\",\"reference\":\"\","
           "\"search_target\":{{\"subjects\":[",
           query.value == 0 ? "" : ",");
    for (usize index = 0; index < ctx.target_names.size(); ++index)
      append(out, "{}\"{}\"", index == 0 ? "" : ",", json_escape(ctx.target_names[index]));
    append(out,
           "]}},\"params\":{{\"expect\":0,\"sc_match\":{},\"sc_mismatch\":{},\"gap_open\":{},"
           "\"gap_extend\":{}}},\"results\":{{\"search\":{{\"query_id\":\"{}\","
           "\"query_title\":\"{}\",\"query_len\":{},\"hits\":[",
           sc.match,
           sc.mismatch,
           -sc.gap_open,
           -sc.gap_extend,
           json_escape(query_name),
           json_escape(description),
           query_len);
  }

  usize number = 0;
  for (const Hit &hit : result.hits) {
    const Alignment &a = hit.alignment;
    const auto cigar = cigar_of(result, a);
    const Stats stats = stats_of(cigar);
    const std::string &target_name = ctx.target_names[hit.target.value];
    const std::string target_description = seq_description(ctx.targets, hit.target, "target_");
    const usize target_len = seq_get(ctx.targets, hit.target).size();
    ++number;
    if (format == Format::BlastTabular) {
      append(out,
             "{}\t{}\t{:.3f}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
             query_name,
             target_name,
             percent(stats.matches, stats.length),
             stats.length,
             stats.mismatches,
             stats.gap_opens,
             a.query_begin + 1,
             a.query_end,
             a.target_begin + 1,
             a.target_end,
             a.score);
      continue;
    }
    const AlignedText text =
        text_of(seq_get(ctx.queries, query), seq_get(ctx.targets, hit.target), a, cigar);
    if (format == Format::BlastPairwise) {
      append(out,
             ">{}\n\n Score = {} (raw)\n Identities = {}/{} ({:.0f}%), Gaps = {}/{}\n\n",
             target_description,
             a.score,
             stats.matches,
             stats.length,
             percent(stats.matches, stats.length),
             gap_bases(stats),
             stats.length);
      append_wrapped(out, text, a, "Query ", "Sbjct ");
    } else if (format == Format::BlastXml) {
      append(
          out,
          "        <Hit>\n          <Hit_num>{}</Hit_num>\n          <Hit_id>{}</Hit_id>\n"
          "          <Hit_def>{}</Hit_def>\n          <Hit_accession>{}</Hit_accession>\n"
          "          <Hit_len>{}</Hit_len>\n          <Hit_hsps><Hsp>\n"
          "            <Hsp_num>1</Hsp_num>\n            <Hsp_bit-score>0</Hsp_bit-score>\n"
          "            <Hsp_score>{}</Hsp_score>\n            <Hsp_evalue>0</Hsp_evalue>\n"
          "            <Hsp_query-from>{}</Hsp_query-from>\n"
          "            <Hsp_query-to>{}</Hsp_query-to>\n"
          "            <Hsp_hit-from>{}</Hsp_hit-from>\n            <Hsp_hit-to>{}</Hsp_hit-to>\n"
          "            <Hsp_query-frame>1</Hsp_query-frame>\n"
          "            <Hsp_hit-frame>1</Hsp_hit-frame>\n"
          "            <Hsp_identity>{}</Hsp_identity>\n"
          "            <Hsp_positive>{}</Hsp_positive>\n            <Hsp_gaps>{}</Hsp_gaps>\n"
          "            <Hsp_align-len>{}</Hsp_align-len>\n            <Hsp_qseq>{}</Hsp_qseq>\n"
          "            <Hsp_hseq>{}</Hsp_hseq>\n            <Hsp_midline>{}</Hsp_midline>\n"
          "          </Hsp></Hit_hsps>\n        </Hit>\n",
          number,
          xml_escape(target_name),
          xml_escape(target_description),
          xml_escape(target_name),
          target_len,
          a.score,
          a.query_begin + 1,
          a.query_end,
          a.target_begin + 1,
          a.target_end,
          stats.matches,
          stats.matches,
          gap_bases(stats),
          stats.length,
          text.query,
          text.target,
          text.middle);
    } else {
      const std::string name = json_escape(target_name);
      append(out,
             "{}{{\"num\":{},\"description\":[{{\"id\":\"{}\",\"accession\":\"{}\",\"title\":\"{}"
             "\"}}],"
             "\"len\":{},\"hsps\":[{{\"num\":1,\"bit_score\":0,\"score\":{},\"evalue\":0,"
             "\"identity\":{},\"positive\":{},\"query_from\":{},\"query_to\":{},\"query_frame\":1,"
             "\"hit_from\":{},\"hit_to\":{},\"hit_frame\":1,\"gaps\":{},\"align_len\":{},"
             "\"qseq\":\"{}\",\"hseq\":\"{}\",\"midline\":\"{}\"}}]}}",
             number == 1 ? "" : ",",
             number,
             name,
             name,
             json_escape(target_description),
             target_len,
             a.score,
             stats.matches,
             stats.matches,
             a.query_begin + 1,
             a.query_end,
             a.target_begin + 1,
             a.target_end,
             gap_bases(stats),
             stats.length,
             json_escape(text.query),
             json_escape(text.target),
             json_escape(text.middle));
    }
  }

  if (format == Format::BlastPairwise && result.hits.empty()) {
    out += "***** No hits found *****\n\n";
  } else if (format == Format::BlastXml) {
    append(out,
           "      </Iteration_hits>\n      <Iteration_stat><Statistics>\n"
           "        <Statistics_db-num>{}</Statistics_db-num>\n"
           "        <Statistics_db-len>{}</Statistics_db-len>\n"
           "        <Statistics_hsp-len>0</Statistics_hsp-len>\n"
           "        <Statistics_eff-space>0</Statistics_eff-space>\n"
           "        <Statistics_kappa>0</Statistics_kappa>\n"
           "        <Statistics_lambda>0</Statistics_lambda>\n"
           "        <Statistics_entropy>0</Statistics_entropy>\n"
           "      </Statistics></Iteration_stat>\n    </Iteration>\n",
           seq_count(ctx.targets),
           ctx.targets.bases.size());
  } else if (format == Format::BlastJson) {
    append(out,
           "],\"stat\":{{\"db_num\":{},\"db_len\":{},\"hsp_len\":0,\"eff_space\":0,\"kappa\":0,"
           "\"lambda\":0,\"entropy\":0}}}}}}}}}}",
           seq_count(ctx.targets),
           ctx.targets.bases.size());
  }
  return out;
}

// ---------------------------------------------------------------------------
// Public interface

static bool is_sam(Format format) {
  return format == Format::Sam || format == Format::Bam || format == Format::Cram;
}

static bool is_blast(Format format) {
  return format == Format::BlastPairwise || format == Format::BlastTabular ||
         format == Format::BlastXml || format == Format::BlastJson;
}

Format out_format(std::string_view path, Format requested) {
  if (path.empty())
    fatal("output path must not be empty");
  if (requested != Format::Automatic)
    return requested;
  if (path == "-")
    fatal("--output-format is required when writing to standard output");
  std::string lowered(path);
  std::ranges::transform(lowered, lowered.begin(), [](unsigned char c) {
    return static_cast<char>(std::tolower(c));
  });
  constexpr std::pair<std::string_view, Format> SUFFIXES[]{
      {".sam", Format::Sam},
      {".bam", Format::Bam},
      {".cram", Format::Cram},
      {".paf", Format::Paf},
      {".psl", Format::Psl},
      {".blast.xml", Format::BlastXml},
      {".blastxml", Format::BlastXml},
      {".blast.json", Format::BlastJson},
      {".blastjson", Format::BlastJson},
      {".blast.txt", Format::BlastPairwise},
      {".blastpair", Format::BlastPairwise},
      {".blast6", Format::BlastTabular},
      {".tsv", Format::BlastTabular},
      {".cigar", Format::ExonerateCigar},
      {".vulgar", Format::ExonerateVulgar},
      {".emboss", Format::EmbossPair},
      {".pair", Format::EmbossPair},
  };
  for (const auto &[suffix, format] : SUFFIXES)
    if (lowered.ends_with(suffix))
      return format;
  fatal("unable to infer output format from path: {}", path);
}

OutContext out_context(const SeqStore &queries,
                       const SeqStore &targets,
                       Scoring scoring,
                       std::string target_path,
                       Format format) {
  OutContext ctx{queries, targets, scoring, std::move(target_path), {}, {}};
  const bool sam = is_sam(format);
  for (usize index = 0; index < seq_count(queries); ++index) {
    std::string name = seq_name(queries, SeqId{static_cast<u32>(index)}, "query_");
    ctx.query_names.push_back(sam ? sam_name(std::move(name)) : std::move(name));
  }
  std::unordered_set<std::string> used;
  for (usize index = 0; index < seq_count(targets); ++index) {
    std::string name = seq_name(targets, SeqId{static_cast<u32>(index)}, "target_");
    if (sam) {
      const std::string base = sam_name(std::move(name));
      name = base;
      for (usize suffix = 2; !used.insert(name).second; ++suffix)
        name = std::format("{}_{}", base, suffix);
    }
    ctx.target_names.push_back(std::move(name));
  }
  return ctx;
}

std::string out_encode(Format format,
                       const OutContext &ctx,
                       SeqId query,
                       const AlignResult &result) {
  switch (format) {
  case Format::Sam:
  case Format::Bam:
  case Format::Cram:
    return encode_sam(ctx, query, result);
  case Format::Paf:
    return encode_paf(ctx, query, result);
  case Format::Psl:
    return encode_psl(ctx, query, result);
  case Format::BlastPairwise:
  case Format::BlastTabular:
  case Format::BlastXml:
  case Format::BlastJson:
    return encode_blast(format, ctx, query, result);
  case Format::ExonerateCigar:
  case Format::ExonerateVulgar:
    return encode_exonerate(format, ctx, query, result);
  case Format::EmbossPair:
    return encode_emboss(ctx, query, result);
  case Format::Automatic:
    break;
  }
  std::unreachable();
}

struct Out {
  std::string path;
  std::string footer;
  FILE *file = nullptr;
  samFile *sam = nullptr;
  sam_hdr_t *header = nullptr;
  bam1_t *record = nullptr;
  kstring_t line{};
};

Out *out_open(std::string_view path, Format format, const OutContext &ctx) {
  Out *out = new Out{.path = std::string(path)};
  const std::string header = is_sam(format)     ? sam_header(ctx)
                             : is_blast(format) ? blast_header(format, ctx)
                                                : "";
  out->footer = is_blast(format) ? blast_footer(format, ctx) : "";

  if (format == Format::Bam || format == Format::Cram) {
    const std::string index = ctx.target_path + ".fai";
    std::error_code error;
    if (format == Format::Cram && (!std::filesystem::exists(index, error) || error))
      fatal("CRAM output requires an indexed target FASTA: {}", index);
    out->sam = sam_open(out->path.c_str(), format == Format::Bam ? "wb" : "wc");
    if (!out->sam)
      fatal("unable to open output file: {}", out->path);
    if (format == Format::Cram && hts_set_fai_filename(out->sam, ctx.target_path.c_str()) < 0)
      fatal("unable to use target FASTA as CRAM reference: {}", ctx.target_path);
    out->header = sam_hdr_parse(header.size(), header.c_str());
    out->record = bam_init1();
    if (!out->header || !out->record || sam_hdr_write(out->sam, out->header) < 0)
      fatal("unable to write SAM header to: {}", out->path);
    return out;
  }

  out->file = path == "-" ? stdout : std::fopen(out->path.c_str(), "wb");
  if (!out->file)
    fatal("unable to open output file: {}", out->path);
  out_write(out, header);
  return out;
}

void out_write(Out *out, std::string_view text) {
  if (out->file) {
    if (std::fwrite(text.data(), 1, text.size(), out->file) != text.size())
      fatal("unable to write output file: {}", out->path);
    return;
  }
  for (usize begin = 0; begin < text.size();) {
    const usize end = std::min(text.find('\n', begin), text.size());
    out->line.l = 0;
    kputsn(text.data() + begin, static_cast<int>(end - begin), &out->line);
    if (sam_parse1(&out->line, out->header, out->record) < 0 ||
        sam_write1(out->sam, out->header, out->record) < 0)
      fatal("unable to write SAM record to: {}", out->path);
    begin = end + 1;
  }
}

void out_close(Out *out) {
  if (out->sam) {
    if (sam_close(out->sam) < 0)
      fatal("unable to finish output file: {}", out->path);
    sam_hdr_destroy(out->header);
    bam_destroy1(out->record);
    ks_free(&out->line);
  } else {
    out_write(out, out->footer);
    if (std::fflush(out->file) != 0 || (out->file != stdout && std::fclose(out->file) != 0))
      fatal("unable to finish output file: {}", out->path);
  }
  delete out;
}

} // namespace actoralign
