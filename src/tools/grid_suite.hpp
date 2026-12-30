#pragma once
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <intrin.h>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <stdexcept>
#include <thread>

namespace mars::bench {
namespace fs=std::filesystem;
inline std::string utf8(const std::wstring& s) {
    const int n=WideCharToMultiByte(CP_UTF8,0,s.data(),int(s.size()),nullptr,0,nullptr,nullptr);
    std::string bytes(n,' ');
    if(n) WideCharToMultiByte(CP_UTF8,0,s.data(),int(s.size()),bytes.data(),n,nullptr,nullptr);
    return bytes;
}

inline fs::path executable() {
    std::wstring path(32768,0);
    const auto n=GetModuleFileNameW(nullptr,path.data(),DWORD(path.size()));
    if(!n || n>=path.size()) throw std::runtime_error("Не удалось определить путь программы");
    path.resize(n);
    return fs::path(path);
}

struct Handle {
    HANDLE value;
    explicit Handle(HANDLE h=nullptr):value(h) {}
    Handle(const Handle&)=delete;
    Handle& operator=(const Handle&)=delete;
    void close() {
        if(value && value!=INVALID_HANDLE_VALUE) CloseHandle(value);
        value=nullptr;
    }
    ~Handle() { close(); }
};

struct Log {
    fs::path path;
    Handle file;
    bool ok=true;
    explicit Log(const fs::path& exe) {
        SYSTEMTIME t{};
        GetLocalTime(&t);
        wchar_t stamp[80]{};
        swprintf_s(stamp,L"-%04u%02u%02u-%02u%02u%02u-%03u-%lu.txt",
                   t.wYear,t.wMonth,t.wDay,t.wHour,t.wMinute,t.wSecond,t.wMilliseconds,GetCurrentProcessId());
        const auto name=exe.stem().wstring()+stamp;
        auto create=[&](const fs::path& directory) {
            path=directory/name;
            file.value=CreateFileW(path.c_str(),GENERIC_WRITE,FILE_SHARE_READ,nullptr,CREATE_NEW,
                                   FILE_ATTRIBUTE_NORMAL,nullptr);
            return file.value!=INVALID_HANDLE_VALUE;
        };
        if(!create(exe.parent_path())) {
            std::wstring local(32768,0);
            DWORD n=GetEnvironmentVariableW(L"LOCALAPPDATA",local.data(),DWORD(local.size()));
            if(!n || n>=local.size()) throw std::runtime_error("Нет доступа к папке отчётов");
            local.resize(n);
            auto folder=fs::path(local)/L"Terraformania"/L"Benchmarks";
            std::error_code ec;
            fs::create_directories(folder,ec);
            if(ec || !create(folder)) throw std::runtime_error("Не удалось создать файл отчёта");
        }
        write("\xef\xbb\xbf",3);
    }
    void write(const char* data,DWORD bytes) {
        DWORD done=0;
        if(!WriteFile(file.value,data,bytes,&done,nullptr) || done!=bytes) ok=false;
    }
    void print(const std::string& msg) {
        std::fwrite(msg.data(),1,msg.size(),stdout);
        std::fflush(stdout);
        write(msg.data(),DWORD(msg.size()));
    }
};

// Only one world in memory at a time. Capture output from the actual
// standalone binary, including all diagnostics before a possible failure.
inline DWORD measure(const fs::path& image,bool warp,bool cudaOnly,Log& log) {
    SECURITY_ATTRIBUTES inheritable{sizeof(SECURITY_ATTRIBUTES),nullptr,TRUE};
    Handle input(CreateFileW(L"NUL",GENERIC_READ,FILE_SHARE_READ|FILE_SHARE_WRITE,
                              &inheritable,OPEN_EXISTING,0,nullptr));
    Handle reader,writer;
    if(input.value==INVALID_HANDLE_VALUE || !CreatePipe(&reader.value,&writer.value,&inheritable,0) ||
       !SetHandleInformation(reader.value,HANDLE_FLAG_INHERIT,0))
        throw std::runtime_error("Не удалось открыть канал измерений");
    STARTUPINFOW start{};
    start.cb=sizeof(start);
    start.dwFlags=STARTF_USESTDHANDLES;
    start.hStdInput=input.value;
    start.hStdOutput=start.hStdError=writer.value;
    PROCESS_INFORMATION process{};
    auto cmd=L"\""+image.wstring()+L"\" --bench "+(warp ? L"--column-warp" : cudaOnly ? L"--column-cuda" : L"--column-all");
    if(!CreateProcessW(image.c_str(),cmd.data(),nullptr,nullptr,TRUE,0,nullptr,nullptr,&start,&process)) {
        const DWORD error=GetLastError();
        log.print("Не удалось запустить "+utf8(image.filename().wstring())+
                  ". Код Windows "+std::to_string(error)+"\r\n");
        return 1;
    }
    Handle worker(process.hProcess),thread(process.hThread);
    writer.close();
    char buffer[4096];
    DWORD size=0;
    while(ReadFile(reader.value,buffer,sizeof(buffer),&size,nullptr) && size)
        log.print(std::string(buffer,size));
    const bool received=GetLastError()==ERROR_BROKEN_PIPE;
    reader.close();
    DWORD result=1;
    if(WaitForSingleObject(worker.value,INFINITE)!=WAIT_OBJECT_0 ||
       !GetExitCodeProcess(worker.value,&result) || !received) return 1;
    return result;
}

inline std::string cpu() {
    int regs[4]{};
    __cpuid(regs,int(0x80000000u));
    if(unsigned(regs[0])<0x80000004u) return "x64";
    char model[49]{};
    for(int i=0;i<3;++i) {
        __cpuid(regs,int(0x80000002u+i));
        std::memcpy(model+16*i,regs,16);
    }
    return model;
}

inline int suite(bool all,bool warp,bool cudaOnly) try {
    const auto exe=executable();
    Log log(exe);
    const auto path=utf8(log.path.wstring());
    std::printf("Отчёт  %s\n",path.c_str());
    MEMORYSTATUSEX memory{};
    memory.dwLength=sizeof(memory);
    GlobalMemoryStatusEx(&memory);
    log.print("Terraformania  |  Тест физики без отрисовки\r\nCPU  "+cpu()+
              "  |  Потоков  "+std::to_string(std::thread::hardware_concurrency())+
              "  |  ОЗУ, МиБ  "+std::to_string(memory.ullTotalPhys/1048576)+"\r\n");
    log.print(warp ? "WARP выполняется программно. Ускорение видеокарты не измеряется.\r\n"
                   : cudaOnly ? "Сравнение CPU и CPU + CUDA (NVIDIA).\r\n"
                   : "Сравнение CPU, CPU + DirectCompute (GPU) и CPU + CUDA (NVIDIA).\r\n");
    log.print("Шаг 1 час. Прогрев 3 шага, замер 20 шагов. Время в мс. Меньше — быстрее.\r\n"
              "В строках RESULT коэффициент ratio равен отношению медиан CPU и гибридного режима.\r\n"
              "Значение выше 1 означает ускорение. Большие сетки могут занять несколько минут.\r\n");
    constexpr const wchar_t* sizes[]={L"120x60",L"240x120",L"480x240",L"960x480"};
    const unsigned total=all ? 4 : 1;
    unsigned completed=0;
    for(unsigned i=0;i<total && log.ok;++i) {
        const auto image=all ? exe.parent_path()/(std::wstring(L"Mars-")+sizes[i]+L".exe") : exe;
        log.print("\r\n["+std::to_string(i+1)+"/"+std::to_string(total)+"]  "+
                  utf8(image.filename().wstring())+"\r\n");
        const auto status=measure(image,warp,cudaOnly,log);
        if(!status) ++completed;
        else log.print("Сравнение не завершено. Код "+std::to_string(status)+"\r\n");
    }
    log.print("\r\nЗавершено сравнений  completed="+std::to_string(completed)+"/"+std::to_string(total)+"\r\n");
    if(!log.ok || !FlushFileBuffers(log.file.value)) throw std::runtime_error("Ошибка записи отчёта");
    std::printf("Отчёт сохранён  %s\n",path.c_str());
    return completed==total ? 0 : 1;
} catch(const std::exception& e) {
    std::fprintf(stderr,"Ошибка запуска. %s\n",e.what());
    return 1;
}

inline int launch(bool all,bool warp,bool interactive,bool cudaOnly=false) {
    const auto codePage=GetConsoleOutputCP();
    if(codePage) SetConsoleOutputCP(CP_UTF8);
    const int status=suite(all,warp,cudaOnly);
    DWORD processes[2]{};
    DWORD inputMode=0;
    if(interactive && GetConsoleProcessList(processes,2)==1 &&
       GetConsoleMode(GetStdHandle(STD_INPUT_HANDLE),&inputMode)) {
        std::puts("Нажмите Enter, чтобы закрыть окно.");
        std::getchar();
    }
    if(codePage) SetConsoleOutputCP(codePage);
    return status;
}
} // namespace mars::bench
