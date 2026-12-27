"""
HPCCS-DEV 1.0
Image for the development of HPCCS
(High Performance Collision Cross Section Calculation).
It has the tools to build, debug and document HPCCS. The source code is not
in the image: mount the repository when you run the container.

Contents:
  Ubuntu 26.04
  GCC 16 (default gcc and g++, with OpenMP)
  CMake 3.31.9 (HPCCS needs 3.16 or newer), Ninja, ccache
  Debugging: gdb
  Documentation: Doxygen, Graphviz
  Python 3 (pip, development headers, SciPy)
  Other tools: git, git-lfs, wget, vim, gfortran, autotools

Create the image (in the repository root):
  hpccm --recipe hpccs-hpccm-recipe.py --format docker > Dockerfile
  docker build -t hpccs-dev - < Dockerfile

Build HPCCS in the container:
  docker run --rm -it -v "$PWD":/hpccs -w /hpccs hpccs-dev bash
  cmake -B build-docker
  cmake --build build-docker -j
"""
# pylint: disable=invalid-name, undefined-variable, used-before-assignment
# pylama: ignore=E0602
# Add the docstring above to the top of the Dockerfile
Stage0 += comment(__doc__.strip(), reformat=False)

# Image recipe
Stage0 += comment('Set the ubuntu version to 26.04.')
Stage0 += baseimage(image='ubuntu:26.04')

Stage0 += comment('Install the required packages.')


# Build, debugging and documentation tools
Stage0 += packages(
    apt=[
        'autoconf',
        'automake',
        'build-essential',
        'ca-certificates',
        'ccache',
        'graphviz',
        'doxygen',
        'gdb',
        'gfortran',
        'git',
        'git-lfs',
        'gnupg',
        'gzip',
        'libglib2.0-dev',
        'libssl-dev',
        'ninja-build',
        'openssh-client',
        'pdsh',
        'pkg-config',
        'wget',
        'vim',
        'libzfp-dev'
    ],
)

Stage0 += shell(commands=['git lfs install'])
Stage0 += shell(commands=['apt-get update'])
Stage0 += shell(commands=['apt install software-properties-common -y'])
Stage0 += shell(commands=['apt install python3-pip -y'])
# GCC 16 from the Ubuntu toolchain PPA, set as the default gcc and g++
Stage0 += shell(commands=['add-apt-repository -y ppa:ubuntu-toolchain-r/test'])
Stage0 += shell(commands=['apt-get -y install gcc-16 g++-16'])
Stage0 += shell(commands=['apt upgrade -y']) 
Stage0 += shell(commands=['update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-16 110 --slave /usr/bin/g++ g++ /usr/bin/g++-16'])

# Python 3 with the development headers
python = python(python2=False, devel=True)
Stage0 += python

# "python" command and SciPy
Stage0 += packages(
    apt=[
        # 'python3-distutils',
        # 'python3-psutil',
        'python-is-python3',
        'python3-scipy'
    ]
)

# CMake (eula=True accepts the CMake license)
Stage0 += cmake(eula=True, version='3.31.9')