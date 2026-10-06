#pragma once

#include <expected>
#include <string>
#include <string_view>

#include "align/align.h"

namespace actoralign::input {

[[nodiscard]] std::expected<std::string, std::string> read_file(std::string_view path);
[[nodiscard]] std::expected<SequenceStore, std::string> parse_fasta(std::string_view file);

} // namespace actoralign::input
