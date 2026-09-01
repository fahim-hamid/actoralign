#pragma once

#include <expected>
#include <string>
#include <string_view>

#include "align/align.h"

namespace actoralign::input {

[[nodiscard]] std::expected<SequenceStore, std::string> read_fasta(std::string_view path);

} // namespace actoralign::input
