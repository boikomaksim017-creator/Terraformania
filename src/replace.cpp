#include "replace.hpp"
#include <fstream>
#include <string>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace mars::storage {
namespace fs=std::filesystem;
bool replaceFile(const fs::path& path,const std::vector<char>& data) {
    auto temp=path;
#ifdef _WIN32
    temp+=L"."+std::to_wstring(GetCurrentProcessId())+L".tmp";
#else
    temp+=".tmp";
#endif
    std::ofstream out(temp,std::ios::binary|std::ios::trunc);
    if(!out) return false;
    out.write(data.data(),std::streamsize(data.size()));
    out.close();
    if(out) {
#ifdef _WIN32
        if(MoveFileExW(temp.c_str(),path.c_str(),MOVEFILE_REPLACE_EXISTING|MOVEFILE_WRITE_THROUGH)) return true;
#else
        std::error_code ec;
        fs::rename(temp,path,ec);
        if(!ec) return true;
#endif
    }
    std::error_code ignored;
    fs::remove(temp,ignored);
    return false;
}
} // namespace mars::storage
