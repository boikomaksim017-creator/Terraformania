#pragma once
#include <filesystem>
#include <vector>
namespace mars::storage {
bool replaceFile(const std::filesystem::path&,const std::vector<char>&);
}
