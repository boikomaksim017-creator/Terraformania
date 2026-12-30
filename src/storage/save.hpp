#pragma once
#include "format.hpp"
#include <filesystem>

namespace mars::storage {
namespace fs=std::filesystem;
bool write(const fs::path& path,const Save& s);
bool read(const fs::path& path,Save& dest);
} // namespace mars::storage
