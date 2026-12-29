# HPCCS-DEV 1.0
# This image is used for development of HPCCS
# (High Performance Collision Cross Section Calculation).
# 
# Contents:
#   Ubuntu 26.04
#   GCC 16 (g++, OpenMP)
#   CMAKE 3.31.9
#   TOOLS (git, ccache, wget, ninja-build, gdb)
#   Python 3 (scipy)

# Set the ubuntu version to 26.04.

FROM ubuntu:26.04

# Install the required packages.

RUN apt-get update -y && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        autoconf \
        automake \
        build-essential \
        ca-certificates \
        ccache \
        doxygen \
        gdb \
        gfortran \
        git \
        git-lfs \
        gnupg \
        graphviz \
        gzip \
        libglib2.0-dev \
        libssl-dev \
        libzfp-dev \
        ninja-build \
        openssh-client \
        pdsh \
        pkg-config \
        vim \
        wget && \
    rm -rf /var/lib/apt/lists/*

RUN git lfs install

RUN apt-get update

RUN apt install software-properties-common -y

RUN apt install python3-pip -y

RUN add-apt-repository -y ppa:ubuntu-toolchain-r/test

RUN apt-get -y install gcc-16 g++-16

RUN apt upgrade -y

RUN update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-16 110 --slave /usr/bin/g++ g++ /usr/bin/g++-16

# Python
RUN apt-get update -y && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        python3 \
        python3-dev && \
    rm -rf /var/lib/apt/lists/*

RUN apt-get update -y && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        python-is-python3 \
        python3-scipy && \
    rm -rf /var/lib/apt/lists/*

# CMake version 3.31.9
RUN apt-get update -y && \
    DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        make \
        wget && \
    rm -rf /var/lib/apt/lists/*
RUN mkdir -p /var/tmp && wget -q -nc -P /var/tmp https://github.com/Kitware/CMake/releases/download/v3.31.9/cmake-3.31.9-linux-x86_64.sh && \
    mkdir -p /usr/local && \
    /bin/sh /var/tmp/cmake-3.31.9-linux-x86_64.sh --prefix=/usr/local --skip-license && \
    rm -rf /var/tmp/cmake-3.31.9-linux-x86_64.sh
ENV PATH=/usr/local/bin:$PATH


