#!/usr/bin/env bash
set -euo pipefail

RAMSPOST_PATH=${RAMSPOST_PATH:-./ramspost_50}
RAMSPOST_INP_PATH=${RAMSPOST_INP_PATH:-./ramspost.inp}
numprocs=${1:-8}

# Capture FPREFIX and GPREFIX string values, ignoring character case
fprefix=$(grep -i 'FPREFIX' ${RAMSPOST_INP_PATH} | sed -E "s/.*FPREFIX\s*=\s*'([^']*)'.*/\1/I")
gprefix=$(grep -i 'GPREFIX' ${RAMSPOST_INP_PATH} | sed -E "s/.*GPREFIX\s*=\s*'([^']*)'.*/\1/I")

# List all files prefixed by FPREFIX to iterate over them, and remove the suffix in order
# to RAMSPOST properly match the file inside its code
prefixes=$(ls ${fprefix}*.vfm -1 | sed 's/-g1\.vfm//' )

# Get the base directories and suffixes of each prefix. Append a dummy '_' to get the
# real base directory
g_suffix=$(basename ${gprefix})
dir_g=$(dirname ${gprefix}_)
# Get absolute path
dir_g=$(cd "${dir_g}" && pwd)

dir_f=$(dirname ${fprefix}_)
# Get absolute path
dir_f=$(cd "${dir_f}" && pwd)

# Since RAMSPOST only reads the ramspost.inp namelist, create a separate folder for each file
for pfx in $prefixes ; do
    f=$(basename ${pfx})
    job_dir=".RAMSPOST_JOB_${f}"

    mkdir -v -p "$job_dir"
    ln -srf ${RAMSPOST_PATH} -t "$job_dir"

    sed -E "s|${fprefix}|${dir_f}/${f}| ; \
     s|${gprefix}|${dir_g}/${g_suffix}|" ${RAMSPOST_INP_PATH} > "$job_dir/ramspost.inp"
done

echo "Executing RAMSPOST_50 with $numprocs processes"
# Process each folder/file in parallel
find ./ -type d -name ".RAMSPOST_JOB_*"  | xargs -P $numprocs -I{} bash -c \
"
    cd {}
    ./ramspost_50
"

rm -rf .RAMSPOST_JOB_*
echo "Done"