## Building Apptainer containers

The pipeline uses Apptainer/Singularity containers stored in the `containers/` directory. Each image is built from its corresponding Apptainer definition (`.def`) file.

### Required containers

The following image filenames must be preserved, as they are referenced directly in `nextflow.config`.

| SIF image | Definition file |
|---|---|
| `sra.sif` | `sra.recovered.def` |
| `fastp_1.1.0.sif` | `fastp_1.1.0.recovered.def` |
| `exonerate_2.4.0_biopython_numpy.sif` | `exonerate_2.4.0_biopython_numpy.recovered.def` |
| `bwa_0.7.19_samtools_1.24_bamutil_1.0.15.sif` | `bwa_0.7.19_samtools_1.24_bamutil_1.0.15.recovered.def` |
| `samtools_1.24_seqkit_2.13.0.sif` | `samtools_1.24_seqkit_2.13.0.recovered.def` |
| `macse_2.07.sif` | `macse_2.07.recovered.def` |
| `seda_cleaning.sif` | `seda_cleaning.def` |
| `filtering.sif` | `filtering.def` |
| `partitionfinder_2.1.1_goalign_0.4.1.sif` | `partitionfinder_goalign.def` |
| `mrbayes_3.2.7a_goalign_0.4.1_gotree_0.4.5.sif` | `mrbayes.def` |

The recovered definitions for MrBayes and PartitionFinder may also be present. The script below prefers the recovered versions where available, otherwise it uses the original definition files.

### Build all containers

From the project root, run:

```bash
cd containers
```

Create a build script named `build_containers.sh`:

```bash
#!/usr/bin/env bash

set -euo pipefail

# Build containers in the current directory.
CONTAINER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$CONTAINER_DIR"

# Select the first available definition file from the candidates.
build_container() {
    local image="$1"
    shift

    local def=""

    for candidate in "$@"; do
        if [[ -f "$candidate" ]]; then
            def="$candidate"
            break
        fi
    done

    if [[ -z "$def" ]]; then
        echo "ERROR: No definition file found for $image"
        echo "Checked: $*"
        exit 1
    fi

    echo
    echo "=========================================="
    echo "Building: $image"
    echo "Definition: $def"
    echo "=========================================="

    apptainer build --fakeroot "$image" "$def"

    echo "Successfully built: $image"
}

# SRA / SRAssembler
build_container \
    sra.sif \
    sra.recovered.def \
    sra.def

# fastp
build_container \
    fastp_1.1.0.sif \
    fastp_1.1.0.recovered.def \
    fastp.def

# Exonerate, Biopython and NumPy
build_container \
    exonerate_2.4.0_biopython_numpy.sif \
    exonerate_2.4.0_biopython_numpy.recovered.def \
    exonerate.def

# BWA, Samtools and BamUtil
build_container \
    bwa_0.7.19_samtools_1.24_bamutil_1.0.15.sif \
    bwa_0.7.19_samtools_1.24_bamutil_1.0.15.recovered.def \
    bwa.def

# Samtools and SeqKit
build_container \
    samtools_1.24_seqkit_2.13.0.sif \
    samtools_1.24_seqkit_2.13.0.recovered.def \
    samtools_seqkit.def

# MACSE
build_container \
    macse_2.07.sif \
    macse_2.07.recovered.def \
    macse.def

# SEDA cleaning
build_container \
    seda_cleaning.sif \
    seda_cleaning.recovered.def \
    seda_cleaning.def

# PhySSU filtering
build_container \
    filtering.sif \
    filtering.recovered.def \
    filtering.def

# PartitionFinder and GoAlign
build_container \
    partitionfinder_2.1.1_goalign_0.4.1.sif \
    partitionfinder_2.1.1_goalign_0.4.1.recovered.def \
    partitionfinder_goalign.def

# MrBayes, GoAlign and GoTree
build_container \
    mrbayes_3.2.7a_goalign_0.4.1_gotree_0.4.5.sif \
    mrbayes_3.2.7a_goalign_0.4.1_gotree_0.4.5.recovered.def \
    mrbayes.def

echo
echo "=========================================="
echo "All containers have been built."
echo "=========================================="

ls -lh *.sif
```

Make the script executable and run it:

```bash
chmod +x build_containers.sh
./build_containers.sh
```

**Note:** This uses `apptainer build --fakeroot`, which requires fakeroot support to be enabled on the system. If it is not available, use an administrator-supported build method, such as:

```bash
sudo apptainer build output.sif definition.def
```

### Verify the resulting images

Check that all expected images exist:

```bash
expected=(
    sra.sif
    fastp_1.1.0.sif
    exonerate_2.4.0_biopython_numpy.sif
    bwa_0.7.19_samtools_1.24_bamutil_1.0.15.sif
    samtools_1.24_seqkit_2.13.0.sif
    macse_2.07.sif
    seda_cleaning.sif
    filtering.sif
    partitionfinder_2.1.1_goalign_0.4.1.sif
    mrbayes_3.2.7a_goalign_0.4.1_gotree_0.4.5.sif
)

for image in "${expected[@]}"; do
    if [[ -f "$image" ]]; then
        echo "[OK] $image"
    else
        echo "[MISSING] $image"
    fi
done
```

Inspect the metadata embedded in each image:

```bash
for image in *.sif; do
    echo
    echo "========== $image =========="
    apptainer inspect "$image"
done
```

You can also check that key executables are available:

```bash
apptainer exec fastp_1.1.0.sif fastp --version
apptainer exec bwa_0.7.19_samtools_1.24_bamutil_1.0.15.sif bwa
apptainer exec samtools_1.24_seqkit_2.13.0.sif samtools --version
apptainer exec samtools_1.24_seqkit_2.13.0.sif seqkit version
apptainer exec macse_2.07.sif macse -h
apptainer exec mrbayes_3.2.7a_goalign_0.4.1_gotree_0.4.5.sif mb
```

### Running the Nextflow pipeline

Once the images have been built, the pipeline can use them through the paths already defined in `nextflow.config`:

```bash
nextflow run main.nf -c nextflow.config
```

No changes to the container filenames in `nextflow.config` should be necessary.
