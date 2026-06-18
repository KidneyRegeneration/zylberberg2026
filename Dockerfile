FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y \
    wget \
    git \
    curl \
    build-essential \
    libxml2-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libfontconfig1-dev \
    libcairo2-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    && rm -rf /var/lib/apt/lists/*

# Install micromamba
RUN curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest \
    | tar -xvj bin/micromamba

RUN mv bin/micromamba /usr/local/bin/

# Micromamba root
ENV MAMBA_ROOT_PREFIX=/opt/micromamba
ENV MAMBA_EXE=/usr/local/bin/micromamba

COPY environment.yml /tmp/environment.yml

# Create environment
RUN micromamba create -y -n devkid -f /tmp/environment.yml

ENV PATH=/opt/micromamba/envs/devkid/bin:$PATH

# Clone repository
RUN git clone -b python-wrapper https://github.com/KidneyRegeneration/DevKidCC /opt/DevKidCC

WORKDIR /opt/DevKidCC
RUN pip install --no-deps -e .
COPY install.R /tmp/install.R
RUN Rscript /tmp/install.R

RUN git clone -b dev-v0.5.0 https://github.com/KidneyRegeneration/DevKidCC /opt/DevKidCC_Rversion
RUN git clone  https://github.com/powellgenomicslab/scPred /opt/scPred

WORKDIR /opt/scPred
RUN Rscript -e 'remotes::install_local("/opt/scPred", upgrade="never")'

WORKDIR /opt/DevKidCC_Rversion
RUN rm -f /opt/DevKidCC_Rversion/.Rprofile
RUN Rscript -e 'remotes::install_local("/opt/DevKidCC_Rversion", upgrade="never")'
RUN pip install -r requirements.txt
# Optional sanity checks
RUN python --version
RUN which python
RUN python -c "import devkidcc"

COPY run_dkcc.R /opt/run_dkcc.R
COPY run_dkcc_batch.sh /opt/run_dkcc_batch.sh
RUN chmod +x /opt/run_dkcc.R
RUN chmod +x  /opt/run_dkcc_batch.sh
CMD ["/bin/bash"]
