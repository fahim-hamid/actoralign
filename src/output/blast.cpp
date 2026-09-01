#include <algorithm>
#include <iomanip>

#include "output/internal.h"

namespace actoralign::output {
namespace {

usize database_length(const SequenceStore &targets) {
  return targets.bases.size();
}

void write_tabular_record(std::ostream &out,
                          const Context &context,
                          const QueryResult &result,
                          const TargetAlignment &target,
                          const AlignmentStats &stats) {
  const double identity =
      stats.length == 0 ? 0.0 : 100.0 * stats.matches / static_cast<double>(stats.length);
  out << sequence_name(context.queries, result.query, "query_") << '\t'
      << sequence_name(context.targets, target.target, "target_") << '\t' << std::fixed
      << std::setprecision(3) << identity << '\t' << stats.length << '\t' << stats.mismatches
      << '\t' << stats.gap_opens << '\t' << target.alignment.query_begin + 1 << '\t'
      << target.alignment.query_end << '\t' << target.alignment.target_begin + 1 << '\t'
      << target.alignment.target_end << '\t' << target.alignment.score << '\n';
}

std::string xml_escape(std::string_view text) {
  std::string result;
  for (char value : text) {
    switch (value) {
    case '&':
      result += "&amp;";
      break;
    case '<':
      result += "&lt;";
      break;
    case '>':
      result += "&gt;";
      break;
    case '"':
      result += "&quot;";
      break;
    case '\'':
      result += "&apos;";
      break;
    default:
      result.push_back(value);
      break;
    }
  }
  return result;
}

std::string json_escape(std::string_view text) {
  std::string result;
  for (char character : text) {
    const unsigned char value = static_cast<unsigned char>(character);
    switch (value) {
    case '\\':
      result += "\\\\";
      break;
    case '"':
      result += "\\\"";
      break;
    case '\n':
      result += "\\n";
      break;
    case '\r':
      result += "\\r";
      break;
    case '\t':
      result += "\\t";
      break;
    default:
      if (value < 0x20) {
        constexpr char hex[] = "0123456789abcdef";
        result += "\\u00";
        result.push_back(hex[value >> 4]);
        result.push_back(hex[value & 0xf]);
      } else {
        result.push_back(static_cast<char>(value));
      }
      break;
    }
  }
  return result;
}

void write_pairwise_alignment(std::ostream &out,
                              usize width,
                              std::string_view target_name,
                              const Alignment &alignment,
                              const AlignmentStats &stats,
                              const AlignedText &text) {
  const double identity =
      stats.length == 0 ? 0.0 : 100.0 * stats.matches / static_cast<double>(stats.length);
  out << '>' << target_name << "\n\n Score = " << alignment.score
      << " (raw)\n Identities = " << stats.matches << '/' << stats.length << " (" << std::fixed
      << std::setprecision(0) << identity
      << "%), Gaps = " << stats.query_gap_bases + stats.target_gap_bases << '/' << stats.length
      << "\n\n";
  usize query_position = alignment.query_begin;
  usize target_position = alignment.target_begin;
  for (usize offset = 0; offset < text.query.size(); offset += width) {
    const usize count = std::min(width, text.query.size() - offset);
    const std::string_view query_line(text.query.data() + offset, count);
    const std::string_view target_line(text.target.data() + offset, count);
    const usize query_start = query_position + 1;
    const usize target_start = target_position + 1;
    query_position +=
        static_cast<usize>(std::count_if(query_line.begin(), query_line.end(), [](char value) {
          return value != '-';
        }));
    target_position +=
        static_cast<usize>(std::count_if(target_line.begin(), target_line.end(), [](char value) {
          return value != '-';
        }));
    out << "Query " << std::setw(8) << query_start << ' ' << query_line << ' ' << query_position
        << '\n'
        << std::string(15, ' ') << std::string_view(text.middle.data() + offset, count) << '\n'
        << "Sbjct " << std::setw(8) << target_start << ' ' << target_line << ' ' << target_position
        << "\n\n";
  }
}

void write_xml_statistics(std::ostream &out, const Context &context) {
  out << "      <Iteration_stat><Statistics>\n"
      << "        <Statistics_db-num>" << context.targets.size() << "</Statistics_db-num>\n"
      << "        <Statistics_db-len>" << database_length(context.targets)
      << "</Statistics_db-len>\n"
      << "        <Statistics_hsp-len>0</Statistics_hsp-len>\n"
      << "        <Statistics_eff-space>0</Statistics_eff-space>\n"
      << "        <Statistics_kappa>0</Statistics_kappa>\n"
      << "        <Statistics_lambda>0</Statistics_lambda>\n"
      << "        <Statistics_entropy>0</Statistics_entropy>\n"
      << "      </Statistics></Iteration_stat>\n";
}

void write_json_statistics(std::ostream &out, const Context &context) {
  out << "\"stat\":{\"db_num\":" << context.targets.size()
      << ",\"db_len\":" << database_length(context.targets)
      << ",\"hsp_len\":0,\"eff_space\":0,\"kappa\":0,\"lambda\":0,\"entropy\":0}";
}

} // namespace

std::expected<BlastWriter, std::string> open_blast(const Config &config,
                                                   Format format,
                                                   const Context &context) {
  AA_ASSERT(config.line_width != 0, "BLAST line width must be greater than zero");
  auto output = open_text_file(config.path);
  if (!output) {
    return std::unexpected(output.error());
  }
  BlastWriter writer{
      .output = std::move(*output), .format = format, .line_width = config.line_width};
  if (format == Format::BlastPairwise) {
    text_stream(writer.output) << "actoralign alignment report\n\n";
  } else if (format == Format::BlastXml) {
    const SequenceId first_query{0};
    const std::string query_name = context.queries.size() == 0
                                       ? "query_0"
                                       : sequence_name(context.queries, first_query, "query_");
    const std::string query_description =
        context.queries.size() == 0 ? query_name
                                    : sequence_description(context.queries, first_query, "query_");
    const usize query_length =
        context.queries.size() == 0 ? 0 : context.queries.sequence(first_query).size();
    text_stream(writer.output)
        << "<?xml version=\"1.0\"?>\n"
        << "<!DOCTYPE BlastOutput PUBLIC \"-//NCBI//NCBI BlastOutput/EN\" "
           "\"https://www.ncbi.nlm.nih.gov/dtd/NCBI_BlastOutput.dtd\">\n"
        << "<BlastOutput>\n"
        << "  <BlastOutput_program>blastn</BlastOutput_program>\n"
        << "  <BlastOutput_version>actoralign</BlastOutput_version>\n"
        << "  <BlastOutput_reference></BlastOutput_reference>\n"
        << "  <BlastOutput_db>" << xml_escape(context.target_fasta_path) << "</BlastOutput_db>\n"
        << "  <BlastOutput_query-ID>" << xml_escape(query_name) << "</BlastOutput_query-ID>\n"
        << "  <BlastOutput_query-def>" << xml_escape(query_description)
        << "</BlastOutput_query-def>\n"
        << "  <BlastOutput_query-len>" << query_length << "</BlastOutput_query-len>\n"
        << "  <BlastOutput_param><Parameters>\n"
        << "    <Parameters_expect>0</Parameters_expect>\n"
        << "    <Parameters_sc-match>" << static_cast<int>(context.scoring.match)
        << "</Parameters_sc-match>\n"
        << "    <Parameters_sc-mismatch>" << static_cast<int>(context.scoring.mismatch)
        << "</Parameters_sc-mismatch>\n"
        << "    <Parameters_gap-open>" << -static_cast<int>(context.scoring.gap_open)
        << "</Parameters_gap-open>\n"
        << "    <Parameters_gap-extend>" << -static_cast<int>(context.scoring.gap_extend)
        << "</Parameters_gap-extend>\n"
        << "  </Parameters></BlastOutput_param>\n"
        << "  <BlastOutput_iterations>\n";
  } else if (format == Format::BlastJson) {
    text_stream(writer.output) << "{\"BlastOutput2\":[";
  }
  return writer;
}

std::expected<void, std::string> write(BlastWriter &writer,
                                       const Context &context,
                                       const QueryResult &result) {
  const std::string query_name = sequence_name(context.queries, result.query, "query_");
  auto &out = text_stream(writer.output);
  if (writer.format == Format::BlastPairwise) {
    out << "Query= " << sequence_description(context.queries, result.query, "query_")
        << "\nLength=" << context.queries.sequence(result.query).size() << "\n\n";
  } else if (writer.format == Format::BlastXml) {
    out << "    <Iteration>\n      <Iteration_iter-num>" << writer.queries_written + 1
        << "</Iteration_iter-num>\n      <Iteration_query-ID>" << xml_escape(query_name)
        << "</Iteration_query-ID>\n      <Iteration_query-def>"
        << xml_escape(sequence_description(context.queries, result.query, "query_"))
        << "</Iteration_query-def>\n      <Iteration_query-len>"
        << context.queries.sequence(result.query).size()
        << "</Iteration_query-len>\n      <Iteration_hits>\n";
  } else if (writer.format == Format::BlastJson) {
    if (!writer.first_query) {
      out << ',';
    }
    writer.first_query = false;
    out << "{\"report\":{\"program\":\"blastn\",\"version\":\"actoralign\","
           "\"reference\":\"\",\"search_target\":{\"subjects\":[";
    for (usize index = 0; index < context.targets.size(); ++index) {
      if (index != 0) {
        out << ',';
      }
      out << '"'
          << json_escape(
                 sequence_name(context.targets, SequenceId{static_cast<u32>(index)}, "target_"))
          << '"';
    }
    out << "]},\"params\":{\"expect\":0,\"sc_match\":" << static_cast<int>(context.scoring.match)
        << ",\"sc_mismatch\":" << static_cast<int>(context.scoring.mismatch)
        << ",\"gap_open\":" << -static_cast<int>(context.scoring.gap_open)
        << ",\"gap_extend\":" << -static_cast<int>(context.scoring.gap_extend)
        << "},\"results\":{\"search\":{\"query_id\":\"" << json_escape(query_name)
        << "\",\"query_title\":\""
        << json_escape(sequence_description(context.queries, result.query, "query_"))
        << "\",\"query_len\":" << context.queries.sequence(result.query).size() << ",\"hits\":[";
  }

  bool first_hit = true;
  usize hit_number = 0;
  for (const TargetAlignment &target : result.alignments) {
    const Alignment &alignment = target.alignment;
    const auto cigar = cigar_for(result, alignment);
    const auto stats = alignment_stats(alignment, cigar);
    const std::string target_name = sequence_name(context.targets, target.target, "target_");
    if (writer.format == Format::BlastTabular) {
      write_tabular_record(out, context, result, target, stats);
    } else if (writer.format == Format::BlastPairwise) {
      const auto text = aligned_text(context.queries.sequence(result.query),
                                     context.targets.sequence(target.target),
                                     alignment,
                                     cigar);
      write_pairwise_alignment(out,
                               writer.line_width,
                               sequence_description(context.targets, target.target, "target_"),
                               alignment,
                               stats,
                               text);
    } else if (writer.format == Format::BlastXml) {
      const auto text = aligned_text(context.queries.sequence(result.query),
                                     context.targets.sequence(target.target),
                                     alignment,
                                     cigar);
      out << "        <Hit>\n          <Hit_num>" << ++hit_number
          << "</Hit_num>\n          <Hit_id>" << xml_escape(target_name)
          << "</Hit_id>\n          <Hit_def>"
          << xml_escape(sequence_description(context.targets, target.target, "target_"))
          << "</Hit_def>\n          <Hit_accession>" << xml_escape(target_name)
          << "</Hit_accession>\n          <Hit_len>"
          << context.targets.sequence(target.target).size()
          << "</Hit_len>\n          <Hit_hsps><Hsp>\n"
          << "            <Hsp_num>1</Hsp_num>\n"
          << "            <Hsp_bit-score>0</Hsp_bit-score>\n"
          << "            <Hsp_score>" << alignment.score << "</Hsp_score>\n"
          << "            <Hsp_evalue>0</Hsp_evalue>\n"
          << "            <Hsp_query-from>" << alignment.query_begin + 1
          << "</Hsp_query-from>\n            <Hsp_query-to>" << alignment.query_end
          << "</Hsp_query-to>\n            <Hsp_hit-from>" << alignment.target_begin + 1
          << "</Hsp_hit-from>\n            <Hsp_hit-to>" << alignment.target_end
          << "</Hsp_hit-to>\n            <Hsp_query-frame>1</Hsp_query-frame>\n"
          << "            <Hsp_hit-frame>1</Hsp_hit-frame>\n"
          << "            <Hsp_identity>" << stats.matches
          << "</Hsp_identity>\n            <Hsp_positive>" << stats.matches
          << "</Hsp_positive>\n            <Hsp_gaps>"
          << stats.query_gap_bases + stats.target_gap_bases
          << "</Hsp_gaps>\n            <Hsp_align-len>" << stats.length
          << "</Hsp_align-len>\n            <Hsp_qseq>" << text.query
          << "</Hsp_qseq>\n            <Hsp_hseq>" << text.target
          << "</Hsp_hseq>\n            <Hsp_midline>" << text.middle
          << "</Hsp_midline>\n          </Hsp></Hit_hsps>\n        </Hit>\n";
    } else {
      const auto text = aligned_text(context.queries.sequence(result.query),
                                     context.targets.sequence(target.target),
                                     alignment,
                                     cigar);
      if (!first_hit) {
        out << ',';
      }
      first_hit = false;
      out << "{\"num\":" << ++hit_number << ",\"description\":[{\"id\":\""
          << json_escape(target_name) << "\",\"accession\":\"" << json_escape(target_name)
          << "\",\"title\":\""
          << json_escape(sequence_description(context.targets, target.target, "target_"))
          << "\"}],\"len\":" << context.targets.sequence(target.target).size()
          << ",\"hsps\":[{\"num\":1,\"bit_score\":0,\"score\":" << alignment.score
          << ",\"evalue\":0,\"identity\":" << stats.matches << ",\"positive\":" << stats.matches
          << ",\"query_from\":" << alignment.query_begin + 1
          << ",\"query_to\":" << alignment.query_end
          << ",\"query_frame\":1,\"hit_from\":" << alignment.target_begin + 1
          << ",\"hit_to\":" << alignment.target_end
          << ",\"hit_frame\":1,\"gaps\":" << stats.query_gap_bases + stats.target_gap_bases
          << ",\"align_len\":" << stats.length << ",\"qseq\":\"" << json_escape(text.query)
          << "\",\"hseq\":\"" << json_escape(text.target) << "\",\"midline\":\""
          << json_escape(text.middle) << "\"}]}";
    }
  }

  if (writer.format == Format::BlastPairwise) {
    if (result.alignments.empty()) {
      out << "***** No hits found *****\n\n";
    }
  } else if (writer.format == Format::BlastXml) {
    out << "      </Iteration_hits>\n";
    write_xml_statistics(out, context);
    out << "    </Iteration>\n";
  } else if (writer.format == Format::BlastJson) {
    out << "],";
    write_json_statistics(out, context);
    out << "}}}}";
  }
  ++writer.queries_written;
  if (!out) {
    return std::unexpected("unable to write BLAST output");
  }
  return {};
}

std::expected<void, std::string> finish(BlastWriter &writer) {
  if (writer.format == Format::BlastPairwise) {
    text_stream(writer.output) << "Queries processed: " << writer.queries_written << '\n';
  } else if (writer.format == Format::BlastXml) {
    text_stream(writer.output) << "  </BlastOutput_iterations>\n</BlastOutput>\n";
  } else if (writer.format == Format::BlastJson) {
    text_stream(writer.output) << "]}\n";
  }
  return finish_text_file(writer.output);
}

} // namespace actoralign::output
