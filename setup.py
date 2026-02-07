"""
Build configuration for pydca C++ extension.
Handles platform-specific compilation flags, especially for OpenMP on macOS.

This file is used alongside pyproject.toml for building the C++ extension.
"""

import os
import sys
import subprocess
import platform
from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext


def get_openmp_flags():
    """
    Determine OpenMP flags based on the platform and available compilers.
    Returns tuple of (compile_args, link_args, has_openmp)
    """
    system = platform.system()
    
    if system == "Darwin":  # macOS
        # Check if libomp is available (typically from Homebrew)
        try:
            # Check for Homebrew's libomp
            result = subprocess.run(
                ["brew", "--prefix", "libomp"],
                capture_output=True, text=True
            )
            if result.returncode == 0:
                libomp_prefix = result.stdout.strip()
                compile_args = [
                    f"-I{libomp_prefix}/include",
                    "-Xpreprocessor", "-fopenmp"
                ]
                link_args = [
                    f"-L{libomp_prefix}/lib",
                    "-lomp"
                ]
                return compile_args, link_args, True
        except FileNotFoundError:
            pass
        
        # If Homebrew libomp not found, compile without OpenMP
        print("Warning: OpenMP not found on macOS. Building without OpenMP support.")
        print("To enable OpenMP, install libomp via Homebrew: brew install libomp")
        return [], [], False
    
    elif system == "Linux":
        # Linux typically has OpenMP support with GCC
        return ["-fopenmp"], ["-fopenmp"], True
    
    elif system == "Windows":
        # MSVC uses /openmp
        return ["/openmp"], [], True
    
    else:
        return [], [], False


class BuildExtWithOpenMP(build_ext):
    """Custom build_ext command that handles OpenMP availability."""
    
    def build_extensions(self):
        # Get OpenMP flags
        omp_compile, omp_link, has_openmp = get_openmp_flags()
        
        for ext in self.extensions:
            # Add OpenMP flags if available
            ext.extra_compile_args.extend(omp_compile)
            ext.extra_link_args.extend(omp_link)
            
            # Define macro to indicate OpenMP availability
            if has_openmp:
                ext.define_macros.append(("_OPENMP", "1"))
        
        build_ext.build_extensions(self)


# Base compile and link arguments (without OpenMP)
base_compile_args = ["-std=c++11", "-O3"]
base_link_args = ["-O3"]

# Add platform-specific flags
if platform.system() == "Darwin":
    # Ensure we use the right stdlib on macOS
    base_compile_args.append("-stdlib=libc++")
    base_link_args.append("-stdlib=libc++")

plmdca_ext = Extension(
    'pydca.plmdca._plmdcaBackend',
    sources=[
        'pydca/plmdca/lbfgs/lib/lbfgs.cpp',
        'pydca/plmdca/plmdca_numerics.cpp',
        'pydca/plmdca/plmdcaBackend.cpp',
    ],
    include_dirs=[
        'pydca/plmdca/include/',
        'pydca/plmdca/lbfgs/include/',
    ],
    extra_compile_args=base_compile_args,
    extra_link_args=base_link_args,
    language="c++",
)

setup(
    ext_modules=[plmdca_ext],
    cmdclass={'build_ext': BuildExtWithOpenMP},
)