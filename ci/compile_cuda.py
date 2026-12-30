"""Build the PTX resource with NVRTC, without installing a GPU driver or SDK."""
import ctypes as ct
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'build'
PTX = OUT / 'terraformania.ptx'
KERNELS = {'mars_down', 'mars_columns', 'mars_thermal', 'mars_horizontal', 'mars_equilibrium'}


def compile_ptx(api):
    api.nvrtcGetErrorString.restype = ct.c_char_p
    program = ct.c_void_p()

    def check(code):
        if code:
            raise RuntimeError(api.nvrtcGetErrorString(code).decode())

    def result(size_func, data_func):
        size = ct.c_size_t()
        check(size_func(program, ct.byref(size)))
        buf = ct.create_string_buffer(size.value)
        check(data_func(program, buf))
        return buf.raw

    source = Path('src/compute/cuda/kernels.cu')
    flags = [b'--std=c++17', b'--device-as-default-execution-space', b'--fmad=false',
             b'--gpu-architecture=compute_75', b'--include-path=src/compute/cuda']
    options = (ct.c_char_p * len(flags))(*flags)
    check(api.nvrtcCreateProgram(ct.byref(program), source.read_bytes(), b'kernels.cu', 0, None, None))
    try:
        status = api.nvrtcCompileProgram(program, len(options), options)
        log = result(api.nvrtcGetProgramLogSize, api.nvrtcGetProgramLog).rstrip(b'\0')
        if log:
            print(log.decode('utf-8', errors='replace'), file=sys.stderr)
        check(status)
        return result(api.nvrtcGetPTXSize, api.nvrtcGetPTX)
    finally:
        check(api.nvrtcDestroyProgram(ct.byref(program)))


def validate(ptx):
    entries = set(re.findall(r'\.entry\s+(\w+)\s*\(', ptx.decode('utf-8')))
    if entries != KERNELS or not ptx.endswith(b'\0'):
        raise ValueError(f'Unexpected PTX module, found {sorted(entries)}')
    print(f'CUDA PTX ({len(ptx)} bytes):', *sorted(entries))


def build():
    # Keep compiler DLLs out of build/, the repository and the player's ZIP.
    # Run the compiler in a child so Windows unlocks both DLLs before cleanup.
    with tempfile.TemporaryDirectory(prefix='mars-nvrtc-') as folder:
        subprocess.run([sys.executable, '-I', '-m', 'pip', '--isolated', '--disable-pip-version-check',
                        'install', '--no-deps', '--only-binary=:all:', '--require-hashes',
                        '--target', folder, '-r', 'ci/requirements-cuda.txt'], check=True)
        subprocess.run([sys.executable, '-I', __file__, '--compile', folder], check=True)
    (OUT / 'cuda.rc').write_text('109 RCDATA "terraformania.ptx"\n', encoding='ascii')
    subprocess.run(['rc', '/nologo', '/fo', 'cuda.res', 'cuda.rc'], cwd=OUT, check=True)


def verify():
    # Inspect as data only, before Defender and the first execution.
    ptx = PTX.read_bytes()
    validate(ptx)
    for name in ('Mars', 'Mars-120x60', 'Mars-240x120', 'Mars-480x240', 'Mars-960x480'):
        if ptx not in (OUT / f'{name}.exe').read_bytes():
            raise ValueError(f'Missing CUDA module in {name}.exe')
        print(f'{name}.exe: PTX verified')


if __name__ == '__main__':
    os.chdir(ROOT)
    if len(sys.argv) == 1:
        build()
    elif sys.argv[1:] == ['--verify']:
        verify()
    elif len(sys.argv) == 3 and sys.argv[1] == '--compile':
        folder = Path(sys.argv[2]).resolve()
        compiler, = folder.rglob('nvrtc64_*.dll')
        builtins, = folder.rglob('nvrtc-builtins64_*.dll')
        with os.add_dll_directory(str(compiler.parent)):
            companion = ct.WinDLL(str(builtins))
            data = compile_ptx(ct.WinDLL(str(compiler)))
        validate(data)
        PTX.write_bytes(data)
    else:
        sys.exit('Usage: python -I ci/compile_cuda.py [--verify]')
