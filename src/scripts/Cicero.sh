#!/usr/bin/env bash

exit_trap() {
    for PID in $(pgrep -P $$); do
        PS_LINE=$(ps --no-header -p $PID)
        if [[ $PS_LINE ]]; then
            echo "Killing $PS_LINE"
            kill -9 $PID
        fi
    done
}
trap exit_trap EXIT

MAX_PORT_NUM=32000
MIN_PORT_NUM=2000

BAMFILE=""
JUNCTIONS=""
REFFA=""
GENOME=""
SAMPLE=""
FILENAME=""
TARGET="TRANSCRIPTOME"
NCORES=
SCAN_BACKEND=rust
ANNOTATION_BACKEND=python
DISCOVERY_BACKEND=python
POSTPROCESS_BACKEND=python
ASSEMBLER=cap3
FERMI_MIN_READS=300
FERMI_MIN_SUPPORT=10
ANNOTATION_TEMP_DIR=
ANNOTATION_CACHE_BYTES=536870912
CICERO_SCRIPTS_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUTDIR=$(pwd)
THRESHOLD=200000
SC_CUTOFF=3
SC_SHIFT=
OPTIMIZE=1
DISABLE_EXCLUDE=0
MAX_CHECKS=200

usage() {
    echo "Cicero.sh [-h] [-n ncores] -b bamfile -g genome -r refdir [-j junctions] [-o outdir] [-t threshold] [-s sc_cutoff] [-c sc_shift] [-p]"
    echo "-p - optimize CICERO, sets sc_cutoff=3 and sc_shift=10 [default true]" 
    echo "-f <file_name> - final results file name [default: final_fusion.txt]"
    echo "-s <num> - minimum number of soft clip support required [default=2]"
    echo "-t <num> - threshold for enabling increased soft clip cutoff [default=200000]"
    echo "-c <num> - clustering distance for grouping similar sites [default=3]"
    echo "-j <file> - junctions file from RNApeg"
    echo "--threads <num> (or -n) - total CPU budget for worker jobs"
    echo "--scan-backend <rust|pysam|perl> - scan/count implementation [default rust]"
    echo "--postprocess-backend <perl|python> - annotation/frame/ranking runtime [default python]"
    echo "--discovery-backend <perl|python> - candidate preparation and assembly/discovery runtime [default python]"
    echo "--annotation-backend <perl|python> - annotation implementation [default python]"
    echo "--temp-dir <path> - assembly/annotation/frame scratch root, optionally a tmpfs mount"
    echo "--cache-bytes <num> - total cache budget per Python stage [default 536870912]"
    echo "--assembler <cap3|hybrid> - Python discovery/annotation assembler [default $ASSEMBLER]"
    echo "--fermi-min-reads <num> - hybrid switches to tuned fermi-lite at this bundle size [default 300]"
    echo "--fermi-min-support <num> - weaker/unknown-support candidates retain CAP3 [default 10]"
    echo "--limit-transcript-cache <num> - legacy frame transcript cache limit [default 25]"
    echo "--cache-whole-chrom <0|1> - legacy frame chromosome caching [default 0]"
    echo "--limit-chrom-cache <num> - chromosome cache entry limit [default 2]"
    echo "-d - disable excluded regions file use"
    echo "-max-checks - Set the maximum number of checks for the gfServer. This script waits 10s between checks. Default: 200"
}


###################
### Read inputs ###
###################
while [ ! -z "$1" ]; do
    case "$1" in
        -h) usage && exit 0; shift;;
        -n|--threads) NCORES=$2; shift;;
        --scan-backend) SCAN_BACKEND=$2; shift;;
        --discovery-backend) DISCOVERY_BACKEND=$2; shift;;
        --annotation-backend) ANNOTATION_BACKEND=$2; shift;;
        --postprocess-backend) POSTPROCESS_BACKEND=$2; shift;;
        --assembler) ASSEMBLER=$2; shift;;
        --fermi-min-reads) FERMI_MIN_READS=$2; shift;;
        --fermi-min-support) FERMI_MIN_SUPPORT=$2; shift;;
        --temp-dir) ANNOTATION_TEMP_DIR=$2; shift;;
        --cache-bytes) ANNOTATION_CACHE_BYTES=$2; shift;;
        --limit-transcript-cache|-limit-transcript-cache) export CICERO_TRANSCRIPT_CACHE_LIMIT=$2; shift;;
        --cache-whole-chrom|-cache-whole-chrom) export CICERO_CACHE_WHOLE_CHROM=$2; shift;;
        --limit-chrom-cache|-limit-chrom-cache) export CICERO_CHROM_CACHE_LIMIT=$2; shift;;
        -b) BAMFILE=$2; shift;;
        -j) JUNCTIONS=$2; shift;;
        -r) REFDIR=$2; shift;;
        -g) GENOME=$2; shift;;
        -f) FILENAME=$2; shift;;
        -o) OUTDIR=$2; shift;;
        -t) THRESHOLD=$2; shift;;
        -s) SC_CUTOFF=$2; shift;;
        -c) SC_SHIFT=$2; shift;;
        -p) OPTIMIZE=1;;
        -no-optimize) OPTIMIZE=0;;
        -d) DISABLE_EXCLUDE=1;;
        -max-checks) MAX_CHECKS=$2;;
    esac
    shift
done

case "$SCAN_BACKEND" in
    perl) ;;
    pysam) python3 -c 'import pysam' || exit 1 ;;
    rust) python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import pysam, cicero_rust_scan' "$(dirname "${BASH_SOURCE[0]}")/../python" || exit 1 ;;
    *) echo "ERROR: --scan-backend must be rust, pysam or perl" >&2; exit 1 ;;
esac

case "$DISCOVERY_BACKEND" in
    perl) ;;
    python) python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import pysam, cicero_rust_scan' "$CICERO_SCRIPTS_DIR/../python" || exit 1 ;;
    *) echo "ERROR: --discovery-backend must be perl or python" >&2; exit 1 ;;
esac

case "$POSTPROCESS_BACKEND" in
    perl) ;;
    python) ANNOTATION_BACKEND=python ;;
    *) echo "ERROR: --postprocess-backend must be perl or python" >&2; exit 1 ;;
esac
if [ -n "$ANNOTATION_TEMP_DIR" ]; then
    mkdir -p "$ANNOTATION_TEMP_DIR" || exit 1
    ANNOTATION_TEMP_DIR=$(cd "$ANNOTATION_TEMP_DIR" && pwd) || exit 1
    export CICERO_TMPDIR="$ANNOTATION_TEMP_DIR"
fi
if { [ "$POSTPROCESS_BACKEND" = python ] || [ "$DISCOVERY_BACKEND" = python ]; } && [ -z "$NCORES" ]; then
    NCORES=$(python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); from cicero.resources import available_threads; print(available_threads())' "$CICERO_SCRIPTS_DIR/../python") || exit 1
fi
case "$ANNOTATION_BACKEND" in
    perl) ;;
    python)
        python3 -c 'import sys; sys.path.insert(0, sys.argv[1]); import pysam, cicero_rust_scan' "$CICERO_SCRIPTS_DIR/../python" || exit 1
        ;;
    *) echo "ERROR: --annotation-backend must be perl or python" >&2; exit 1 ;;
esac

case "$ASSEMBLER" in
    cap3) ;;
    hybrid)
        if [ "$DISCOVERY_BACKEND" != python ] || [ "$ANNOTATION_BACKEND" != python ]; then
            echo "ERROR: hybrid assembly requires Python discovery and annotation" >&2; exit 1
        fi
        command -v fml-asm >/dev/null || { echo "ERROR: fml-asm is required for hybrid assembly" >&2; exit 1; }
        ;;
    *) echo "ERROR: --assembler must be cap3 or hybrid" >&2; exit 1 ;;
esac
case "$FERMI_MIN_READS" in
    ''|*[!0-9]*) echo "ERROR: --fermi-min-reads must be a positive integer" >&2; exit 1 ;;
esac
if [ "$FERMI_MIN_READS" -lt 1 ]; then echo "ERROR: --fermi-min-reads must be positive" >&2; exit 1; fi
case "$FERMI_MIN_SUPPORT" in
    ''|*[!0-9]*) echo "ERROR: --fermi-min-support must be a positive integer" >&2; exit 1 ;;
esac
if [ "$FERMI_MIN_SUPPORT" -lt 1 ]; then echo "ERROR: --fermi-min-support must be positive" >&2; exit 1; fi
export CICERO_ASSEMBLER="$ASSEMBLER" CICERO_FERMI_MIN_READS="$FERMI_MIN_READS" CICERO_FERMI_MIN_SUPPORT="$FERMI_MIN_SUPPORT"

PARALLEL_ARG=
if [ $NCORES ]
then
  PARALLEL_ARG="-j $NCORES"
fi

bam_dir=$(dirname ${BAMFILE})
bam_name=$(basename ${BAMFILE} ".bam")
if [[ -f "${bam_dir}/${bam_name}.bai" ]]
then
  ln -s ${bam_dir}/${bam_name}.bai ${BAMFILE}.bai
fi

#######################
### Validate inputs ###
#######################
if [[ ! -f $BAMFILE ]]; then
    >&2 echo "ERROR: Bamfile '$BAMFILE' does not exist"
    usage
    exit 1
elif [[ ! -f $BAMFILE.bai ]]; then
    >&2 echo "ERROR: Bam index (.bai) '$BAMFILE.bai' does not exist"
    usage
    exit 1
elif [[ ! -d $REFDIR ]]; then
    >&2 echo "ERROR: Reference directory '$REFFA' does not exist"
    usage
    exit 1
elif [[ ! $GENOME ]]; then
    >&2 echo "ERROR: GENOME not defined"
    usage
    exit 1
elif [[ $JUNCTIONS && ! -f $JUNCTIONS ]]; then
    >&2 echo "ERROR: Junctions file '$JUNCTIONS' does not exist"
    usage
    exit 1
fi

SAMPLE=$(basename $BAMFILE .bam)
#if [[ $GENOME != "GRCh37-lite" ]]; then
#    >&2 echo "ERROR: Only genome 'GRCh37-lite' is currently supported"
#    exit 1
#fi

# GNU parallel is used only by the legacy stage backends.
if [ "$SCAN_BACKEND" = perl ] || [ "$DISCOVERY_BACKEND" = perl ] || [ "$ANNOTATION_BACKEND" = perl ]; then
    which parallel 2> /dev/null > /dev/null
    RET=$?
    if [ $RET -eq 1 ]; then
        >&2 echo "ERROR: GNU parallel required for Perl backends"
        exit 1
    fi
fi
which gfServer 2> /dev/null > /dev/null
RET=$?
if [ $RET -eq 1 ] 
then
    >&2 echo "ERROR: BLAT required (gfServer)"
    exit 1
fi

cluster_arg=
if [ $SC_SHIFT ] 
then
    echo "Setting SC_SHIFT=$SC_SHIFT"
    cluster_arg="-c $SC_SHIFT"
fi
if [ $OPTIMIZE -eq 1 ]
then
    echo "Optimize: setting SC_SHIFT=10, SC_CUTOFF=3, THRESHOLD=200000"
    SC_SHIFT=10
    SC_CUTOFF=3
    THRESHOLD=200000
    cluster_arg="-c $SC_SHIFT"
fi


# Set inputs
mkdir -p $OUTDIR
cd $OUTDIR
CICERO_RUNDIR=CICERO_RUNDIR
CICERO_DATADIR=CICERO_DATADIR
CICERO_CONFIG=CICERO_CONFIG

##############################
### Construct config files ###
##############################

# Create the config location and set variables to it
CICERO_ROOT=$(readlink -f "$CICERO_SCRIPTS_DIR/../..")
# TODO - need to totall revamp the config files
export SJ_CONFIGS=configs.${HOSTNAME}.$$.tmp
echo "$CICERO_ROOT/configs"
echo "$SJ_CONFIGS"
echo "$OUTDIR"
cp -rf $CICERO_ROOT/configs $SJ_CONFIGS
echo "SJ_CONFIGS=$SJ_CONFIGS"

# Construct the actual config file
for CONFIG_TYPE_DIR in $SJ_CONFIGS/*; do
    CONFIG_TYPE=$(basename $CONFIG_TYPE_DIR)
    for CONFIG_TEMPLATE in $CONFIG_TYPE_DIR/*.template.txt; do
        CONFIG_FILE=$CONFIG_TYPE_DIR/$(basename $CONFIG_TEMPLATE .template.txt).config.txt
        while read KEY VALUE; do
            if [[ $(echo $VALUE | grep '/') ]]; then
                echo -e "$KEY\t$REFDIR$VALUE"
            elif [[ $KEY == BLAT_PORT && $VALUE == 0 ]]; then
                PORT_NUM=$$
                # Check if the port is open or not in our declared port range, if not, choose a random number until we find a free port
                while [[ $(netstat -tulpn 2> /dev/null | grep LISTEN | grep ":$PORT_NUM\b") || ( $PORT_NUM -le $MIN_PORT_NUM || $PORT_NUM -ge $MAX_PORT_NUM )]]; do
                    echo "WARN: Port $PORT_NUM is not available for use. Trying new port..."
                    # Due to the range of RANDOM, we need to narrow it down using some math
                    RANGE=$(($MAX_PORT_NUM-$MIN_PORT_NUM+1))    # Find the total possible numbers we want
                    RAND_PORT_NUM=$RANDOM                       # Assign out the $RANDOM var 
                    let "RAND_PORT_NUM %= $RANGE"               # Mod the $RANDOM var using the range
                    PORT_NUM=$(($RAND_PORT_NUM+$MIN_PORT_NUM)) # Add the resulting number to the min to get it within the range
                done
                echo -e "$KEY\t$PORT_NUM"
            else
                echo -e "$KEY\t$VALUE"
            fi
        done < $CONFIG_TEMPLATE > $CONFIG_FILE
    done
done

FASTA=$(awk -F$'\t' '$1=="FASTA"{print $2}' $SJ_CONFIGS/genome/${GENOME}.config.txt)
TWOBIT=$(awk -F$'\t' '$1=="TWOBIT"{print $2}' $SJ_CONFIGS/genome/${GENOME}.config.txt)
GFSERVER_LOG=gfServer.$(hostname).$$

BLAT_HOST=$(awk -F$'\t' '$1=="BLAT_HOST"{print $2}' $SJ_CONFIGS/genome/${GENOME}.config.txt)
BLAT_PORT=$(awk -F$'\t' '$1=="BLAT_PORT"{print $2}' $SJ_CONFIGS/genome/${GENOME}.config.txt)

##################
### Start BLAT ###
##################

# Start blat server
gfServer status $BLAT_HOST $BLAT_PORT 1> ${GFSERVER_LOG}.out 2> ${GFSERVER_LOG}.err
RETURN_CODE=$?
if [[ $RETURN_CODE != 0 ]]; then
    gfServer start $BLAT_HOST $BLAT_PORT "$TWOBIT" -log=${GFSERVER_LOG}.log -stepSize=5 1>> ${GFSERVER_LOG}.out 2>> ${GFSERVER_LOG}.err  &
    BLAT_SERVER_PID=$!
    RETURN_CODE=1
    echo "Starting local blat server"
    NUM_CHECKS=0
    while [[ $RETURN_CODE != 0 && $NUM_CHECKS -le $MAX_CHECKS ]]; do
        echo "Blat server not yet running ..."
        if  ps -p $BLAT_SERVER_PID > /dev/null; then
            gfServer status $BLAT_HOST $BLAT_PORT 1>> ${GFSERVER_LOG}.out 2>> ${GFSERVER_LOG}.err
            RETURN_CODE=$?
            NUM_CHECKS=$(($NUM_CHECKS + 1))
            sleep 10
        else
            >&2 echo "ERROR: The server has probably died. Please review error logs at below location:"
            >&2 echo "$OUTDIR/${GFSERVER_LOG}.err"
            if [ -e "$OUTDIR/${GFSERVER_LOG}.err" ]
            then
                >&2 cat "$OUTDIR/${GFSERVER_LOG}.err"
            else
                >&2 echo "$OUTDIR/${GFSERVER_LOG}.err does not exist"
            fi
            if [ -e "$OUTDIR/${GFSERVER_LOG}.log" ]
            then
                >&2 cat "$OUTDIR/${GFSERVER_LOG}.log"
            else
                >&2 echo "$OUTDIR/${GFSERVER_LOG}.log does not exist"
            fi
            if [ -e "$OUTDIR/${GFSERVER_LOG}.out" ]
            then
                >&2 cat "$OUTDIR/${GFSERVER_LOG}.out"
            else
                >&2 echo "$OUTDIR/${GFSERVER_LOG}.out does not exist"
            fi
            exit 1
        fi
    done
    if [[ $RETURN_CODE != 0 ]]; then
        >&2 echo "ERROR: Unable to spin up blat server"
        exit 1
    fi
    echo "Blat server is up!"
else
    echo "Blat server is already up!"
fi

# Make config
echo "$SAMPLE" > $CICERO_CONFIG

# Prep datadir
rm -rf $CICERO_DATADIR
mkdir -p $CICERO_DATADIR
mkdir -p $CICERO_DATADIR/$SAMPLE
ln -s $BAMFILE $CICERO_DATADIR/$SAMPLE
ln -s ${BAMFILE}.bai $CICERO_DATADIR/$SAMPLE
ln -s $JUNCTIONS $CICERO_DATADIR/$SAMPLE

# Make rundir
rm -rf $CICERO_RUNDIR
mkdir -p $CICERO_RUNDIR

###############################
### Step 01 - extractSClips ###
###############################

exclude_arg=
if [ $DISABLE_EXCLUDE -eq 1 ]
then
  echo "Disabling excluded regions list"
  exclude_arg="-disable_excludes"
fi

echo "Step 01 - $(date +'%Y.%m.%d %H:%M:%S') - ExtractSClips"
{
LEN=$(getReadLength.sh $BAMFILE)
if [ "$SCAN_BACKEND" != perl ]; then
    scan_args=()
    if [ "$DISABLE_EXCLUDE" -eq 1 ]; then scan_args+=(--disable-excludes); fi
    python3 "$CICERO_SCRIPTS_DIR/scan_bam.py" \
      --backend "$SCAN_BACKEND" --bam "$BAMFILE" --genome-config "$SJ_CONFIGS/genome/${GENOME}.config.txt" \
      --output "$CICERO_DATADIR/$SAMPLE" --read-length "$LEN" \
      --workers "${NCORES:-$(getconf _NPROCESSORS_ONLN)}" --cluster "${SC_SHIFT:-3}" \
      --joblog 01_ExtractSClips.log --command-manifest cmds-01.sh "${scan_args[@]}" || exit 1
else
    get_sc_cmds.pl -i $BAMFILE -genome $GENOME -o $CICERO_DATADIR/$SAMPLE -l $LEN $cluster_arg $exclude_arg > cmds-01.sh
    echo "get_geneInfo.pl -i $BAMFILE -o $CICERO_DATADIR/$SAMPLE -l $LEN -genome $GENOME -s $SAMPLE" >> cmds-01.sh
    parallel --joblog 01_ExtractSClips.log $PARALLEL_ARG < cmds-01.sh || exit 1
fi
} 1> 01_ExtractSClips.out 2> 01_ExtractSClips.err

## QC
shopt -s nullglob
cover_files=($CICERO_DATADIR/$SAMPLE/*.cover)
cover_file_count=${#cover_files[@]}
softclip_count=$(wc -l  $CICERO_DATADIR/$SAMPLE/*.cover | tail -n 1 | awk '{print $1}')
geneinfo=($CICERO_DATADIR/$SAMPLE/*.gene_info.txt)
geneinfo_count=${#geneinfo[@]}

# Check to ensure the number of output files is equal to the expected number
if [ $(wc -l cmds-01.sh | awk '{ print $1} ') -ne $(( $cover_file_count + $geneinfo_count )) ]
then
  exit "Error in ExtractSClips"
fi

for file in ${cover_files[@]}
do 
   if [ ! -s $file ]
   then
     echo "$file has no soft clipped reads"
   fi
done

sc_cutoff_arg=
if [ $THRESHOLD -gt 0 ]
then
  if [ $softclip_count -gt $THRESHOLD ]
  then
     sc_cutoff_arg="-m $SC_CUTOFF"
  fi
fi

########################
### STEP 02 - Cicero ###
########################
echo "Step 02 - $(date +'%Y.%m.%d %H:%M:%S') - Cicero"
{
if [ "$DISCOVERY_BACKEND" = python ]; then
    discovery_args=(--bam "$BAMFILE" --output "$CICERO_DATADIR/$SAMPLE" --sample "$SAMPLE"
      --genome-config "$SJ_CONFIGS/genome/${GENOME}.config.txt"
      --app-config "$SJ_CONFIGS/app/cicero.config.txt" --read-length "$LEN"
      --gene-info "$CICERO_DATADIR/$SAMPLE/${SAMPLE}.gene_info.txt" --split-every 250
      --threads "$NCORES" --cluster "${SC_SHIFT:-3}" --cache-bytes "$ANNOTATION_CACHE_BYTES")
    if [ -n "$sc_cutoff_arg" ]; then discovery_args+=(--minimum-support "$SC_CUTOFF"); fi
    if [ -n "$ANNOTATION_TEMP_DIR" ]; then discovery_args+=(--temp-dir "$ANNOTATION_TEMP_DIR"); fi
    python3 "$CICERO_SCRIPTS_DIR/discover.py" "${discovery_args[@]}" > 02_native_discovery.out || exit 1
    : > cmds-02.sh
    : > 02_Cicero.log
else
prepareCiceroInput.pl -o $CICERO_DATADIR/$SAMPLE -genome $GENOME -p $SAMPLE -l $LEN -s 250 -f $CICERO_DATADIR/$SAMPLE/${SAMPLE}.gene_info.txt $sc_cutoff_arg
for SCFILE in $CICERO_DATADIR/$SAMPLE/$SAMPLE.*.SC; do
    echo "Cicero.pl -i $BAMFILE -o $(echo $SCFILE | sed 's/\.SC//g') -l $LEN -genome $GENOME -f $SCFILE $cluster_arg"
done > cmds-02.sh
assembly_parallel_arg=$PARALLEL_ARG
if [ "$POSTPROCESS_BACKEND" = python ]; then
    assembly_workers=$(( NCORES > 1 ? NCORES - 1 : 1 ))
    assembly_parallel_arg="-j $assembly_workers"
fi
parallel --joblog 02_Cicero.log $assembly_parallel_arg < cmds-02.sh || exit 1
fi
} 1> 02_Cicero.out 2> 02_Cicero.err

#########################
### STEP 03 - Combine ###
#########################
echo "Step 03 - $(date +'%Y.%m.%d %H:%M:%S') - Combine"
{
find $CICERO_DATADIR/$SAMPLE/ -mindepth 2 -type f -name 'unfiltered.fusion.txt' -exec cat {} \; | sort -V -k 9,9 -k 10,10n -k 11,11n > $CICERO_DATADIR/$SAMPLE/unfiltered.fusion.txt
find $CICERO_DATADIR/$SAMPLE/ -mindepth 2 -type f -name 'unfiltered.internal.txt' -exec cat {} \; | sort -V -k 9,9 -k 10,10n -k 11,11n > $CICERO_DATADIR/$SAMPLE/unfiltered.internal.txt
} 1> 03_Combine.out 2> 03_Combine.err

## QC
if [ ! -s $CICERO_DATADIR/$SAMPLE/unfiltered.fusion.txt ]
then
  echo "No fusions in unfiltered data."
fi
if [ ! -s $CICERO_DATADIR/$SAMPLE/unfiltered.internal.txt ]
then
  echo "No internal events in unfiltered data."
fi 

##########################
### STEP 04 - Annotate ###
##########################
echo "Step 04 - $(date +'%Y.%m.%d %H:%M:%S') - Annotate"
{
if [ "$POSTPROCESS_BACKEND" = python ]; then
    postprocess_args=(--bam "$BAMFILE" --data-dir "$CICERO_DATADIR/$SAMPLE" --sample "$SAMPLE"
      --genome-config "$SJ_CONFIGS/genome/${GENOME}.config.txt"
      --app-config "$SJ_CONFIGS/app/cicero.config.txt" --read-length "$LEN"
      --gene-info "$CICERO_DATADIR/$SAMPLE/${SAMPLE}.gene_info.txt"
      --threads "${NCORES:-$(getconf _NPROCESSORS_ONLN)}" --cluster "${SC_SHIFT:-10}"
      --cache-bytes "$ANNOTATION_CACHE_BYTES")
    if [ -n "$ANNOTATION_TEMP_DIR" ]; then postprocess_args+=(--temp-dir "$ANNOTATION_TEMP_DIR"); fi
    if [ -n "$JUNCTIONS" ]; then postprocess_args+=(--junctions "$JUNCTIONS"); fi
    python3 "$CICERO_SCRIPTS_DIR/postprocess.py" "${postprocess_args[@]}" --through-stage annotation || exit 1
elif [ "$ANNOTATION_BACKEND" = python ]; then
    annotation_args=(--bam "$BAMFILE" --output "$CICERO_DATADIR/$SAMPLE"
      --genome-config "$SJ_CONFIGS/genome/${GENOME}.config.txt"
      --app-config "$SJ_CONFIGS/app/cicero.config.txt" --read-length "$LEN" --sample "$SAMPLE"
      --gene-info "$CICERO_DATADIR/$SAMPLE/${SAMPLE}.gene_info.txt"
      --threads "${NCORES:-$(getconf _NPROCESSORS_ONLN)}" --cluster "${SC_SHIFT:-10}"
      --cache-bytes "$ANNOTATION_CACHE_BYTES")
    if [ -n "$ANNOTATION_TEMP_DIR" ]; then annotation_args+=(--temp-dir "$ANNOTATION_TEMP_DIR"); fi
    junction_args=()
    if [ -n "$JUNCTIONS" ]; then junction_args+=(--junctions "$JUNCTIONS"); fi
    # Each annotation command owns the total worker budget. Do not nest the
    # fusion/internal commands under another GNU parallel pool.
    python3 "$CICERO_SCRIPTS_DIR/annotate.py" "${annotation_args[@]}" "${junction_args[@]}" || exit 1
    python3 "$CICERO_SCRIPTS_DIR/annotate.py" "${annotation_args[@]}" --internal || exit 1
else
echo "annotate.pl -i $BAMFILE -o $CICERO_DATADIR/$SAMPLE -genome $GENOME -l $LEN -s $SAMPLE -f $CICERO_DATADIR/$SAMPLE/${SAMPLE}.gene_info.txt -j $JUNCTIONS $cluster_arg" > cmds-04.sh
echo "annotate.pl -i $BAMFILE -o $CICERO_DATADIR/$SAMPLE -genome $GENOME -l $LEN -s $SAMPLE -f $CICERO_DATADIR/$SAMPLE/${SAMPLE}.gene_info.txt -internal $cluster_arg" >> cmds-04.sh
parallel --joblog 04_Annotate.log $PARALLEL_ARG < cmds-04.sh || exit 1

fi

mv $CICERO_DATADIR/$SAMPLE/excluded.new.txt $CICERO_DATADIR/$SAMPLE/excluded.new.fusions.txt
cat $CICERO_DATADIR/$SAMPLE/annotated.fusion.txt $CICERO_DATADIR/$SAMPLE/annotated.internal.txt > $CICERO_DATADIR/$SAMPLE/annotated.all.txt
} 1> 04_Annotate.out 2> 04_Annotate.err

## QC 
if [ $(wc -l $CICERO_DATADIR/$SAMPLE/annotated.all.txt | awk '{ print $1 }') -eq 1 ]
then
  echo "No annotated events found"
fi

########################
### STEP 05 - Filter ###
########################
echo "Step 05 - $(date +'%Y.%m.%d %H:%M:%S') - Filter"
{
if [ "$POSTPROCESS_BACKEND" = python ]; then
    python3 "$CICERO_SCRIPTS_DIR/postprocess.py" "${postprocess_args[@]}" --from-stage frame || exit 1
else
    cicero_filter.sh $CICERO_DATADIR $SAMPLE $GENOME
fi
cp $CICERO_DATADIR/$SAMPLE/final_fusions.txt $CICERO_DATADIR/$SAMPLE/final_fusions.report.html
cp $CICERO_DATADIR/$SAMPLE/final_fusions.txt $CICERO_DATADIR/$SAMPLE/${SAMPLE}.final_fusions.txt
} 1> 05_Filter.out 2> 05_Filter.err

## QC
if  [ $(wc -l $CICERO_DATADIR/$SAMPLE/final_fusions.txt | awk '{ print $1 }') -eq 1 ]
then
  echo "No events found"
fi

###############################
### STEP 06 - Rename output ###
###############################
if [[ -n $FILENAME ]]; then
    echo "Renaming output file: $CICERO_DATADIR/$SAMPLE/final_fusions.txt $CICERO_DATADIR/$SAMPLE/$FILENAME" 2>&1
    cp $CICERO_DATADIR/$SAMPLE/final_fusions.txt $CICERO_DATADIR/$SAMPLE/$FILENAME
fi

############################
### Kill the blat server ###
############################
if [[ $BLAT_SERVER_PID ]]; then
    echo "Killing blat server with pid $BLAT_SERVER_PID" 2>&1
    kill $BLAT_SERVER_PID
fi

############################
### Zip work directory   ###
############################
echo "Zipping working directory"
echo "tar -zcvf cicero_output.tar.gz $OUTDIR/"
cd ..
tar -zcvf cicero_output.tar.gz $OUTDIR/

#############################
### Blow away tmp configs ###
#############################
#rm -rf $SJ_CONFIGS
