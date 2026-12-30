#include "save.hpp"
#include "../platform/replace.hpp"
#include <fstream>

namespace mars::storage {
bool write(const fs::path& path,const Save& s) {
    std::vector<char> data;
    if(path.empty() || !encode(s,data)) return false;
    std::error_code err;
    const auto old=fs::file_size(path,err);
    if(!err) {
        const auto* layout=identify(old);
        if(layout && layout->backup) {
            auto backup=path;
            backup+=layout->backup;
            fs::copy_file(path,backup,fs::copy_options::skip_existing,err);
            if(err) return false;
        }
    }
    return replaceFile(path,data);
}
bool read(const fs::path& path,Save& dest) {
    std::ifstream in(path,std::ios::binary|std::ios::ate);
    const auto size=std::streamoff(in.tellg());
    if(size<0 || !identify(uintmax_t(size))) return false;
    std::vector<char> data(static_cast<size_t>(size));
    in.seekg(0);
    if(!in.read(data.data(),size) || in.peek()!=std::char_traits<char>::eof()) return false;
    return decode(data,dest);
}
} // namespace mars::storage
