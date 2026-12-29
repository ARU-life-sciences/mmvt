#!/usr/bin/env bash
# Differential test of mmvt's BCF reading and writing against bcftools 1.25
# on seeded random data (examples/gen_vcf.rs). For each seed, four sets:
# plain, --bad, --rich (many INFO/FORMAT types and numbers, 0 to 40
# samples) and --rich --bad. For each set:
#   - mmvt's Writer as BCF (raw.bcf, and norm.bcf normalising as it writes)
#     = bcftools view -Ou / norm -Ou of raw.vcf, after gzip -dc;
#   - BCF in (bcftools view -Ob and -Ou of raw.vcf), VCF out: mmvt norm =
#     bcftools norm -f ref.fa under -c e, w, x, wx, c, C, wc and xC (the
#     same success or failure, the same bytes and the same counts), at 1
#     and 4 threads (4 KiB chunks), on stdin, and at -w 0, 10 and 50;
#   - BCF in, BCF out: -O u byte for byte; -O b after gzip -dc, and its
#     compressed bytes counted apart ("compressed" checks);
#   - VCF in, BCF out: -O u byte for byte;
#   - bcftools reads mmvt's BCF back (view of the -O b output = the VCF
#     output);
#   - the rich sets' VCF path: mmvt norm = bcftools norm on the VCF
#     bcftools writes from the BCF;
#   - the rich sets relabelled VCFv4.4 (GT phasing the 4.4 way): view VCF to
#     BCF and BCF to VCF, norm BCF in (VCF and -O u out) and VCF in -O u;
#   - mmvt view = bcftools view: VCF to VCF, VCF to BCF (-O u), BCF to VCF,
#     BCF to BCF (-O u), and -O b compressed.
#
# usage: dev/golden/bcf.sh FIRST_SEED LAST_SEED [WORKDIR]
#   BCFTOOLS: bcftools 1.25 [bcftools on PATH]
#   MMVT, GEN: the binaries [target/release/mmvt, target/release/examples/gen_vcf]
#   KEEP=1 keeps the directory of a seed that differs
# Prints a line per check that differs, then "N checks, M differ (K
# compressed checks, L differ)"; exit 1 if any check differs (compressed
# bytes are reported, not failed: they depend on the libdeflate version).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../.." && pwd)
MMVT=${MMVT:-$repo/target/release/mmvt}
GEN=${GEN:-$repo/target/release/examples/gen_vcf}
BCFTOOLS=${BCFTOOLS:-bcftools}
first=$1
last=$2
base=${3:-${TMPDIR:-/tmp}}
mkdir -p "$base"
command "$BCFTOOLS" --version 2>/dev/null | head -1 | grep -q '^bcftools 1.25$' ||
    { echo "bcf.sh: needs bcftools 1.25 (set BCFTOOLS to its path)" >&2; exit 2; }
bcftools() { command "$BCFTOOLS" "$@"; }
mmvt() { command "$MMVT" "$@"; }

n=0
bad=0
nz=0
badz=0
check() { # NAME COMMAND...: the check passes when COMMAND succeeds
    local name=$1
    shift
    n=$((n + 1))
    if ! "$@"; then
        bad=$((bad + 1))
        keep=1
        echo "DIFF seed=$seed $name"
    fi
}
checkz() { # compressed bytes: counted apart
    local name=$1
    shift
    nz=$((nz + 1))
    if ! "$@"; then
        badz=$((badz + 1))
        echo "COMPRESSED seed=$seed $name"
    fi
}
same() { cmp -s "$1" "$2"; }
samez() { cmp -s <(gzip -dc "$1") <(gzip -dc "$2"); }
both() { [ $(($1 == 0)) -eq $(($2 == 0)) ]; }
counts() { # bcftools' stderr, mmvt's stderr: realigned and case-changed counts
    local bt mt mc ml
    bt=$(sed -n 's/^Lines .*:\t\([0-9]*\)\/[0-9]*\/[0-9]*\/\([0-9]*\)\/.*/\1 \2/p' "$1")
    bt="$bt $(sed -n 's/^Records with case changed:\t//p' "$1")"
    ml=$(grep ' records, ' "$2")
    mt=$(sed -n 's/.* \([0-9,]*\) records, \([0-9,]*\) realigned.*/\1 \2/p' <<<"$ml" | tr -d ,)
    mc=$(sed -n 's/.*, \([0-9,]*\) with letter case changed.*/\1/p' <<<"$ml" | tr -d ,)
    mt="$mt ${mc:-0}"
    [ "$bt" = "$mt" ] || { echo "  counts: bcftools '$bt', mmvt '$mt'"; false; }
}

for seed in $(seq "$first" "$last"); do
    w=$(mktemp -d "$base/mmvt-bcf-$seed.XXXX")
    keep=0
    for mode in plain bad rich richbad; do
        d=$w/$mode
        flags=--bcf
        case $mode in
        bad) flags="$flags --bad" ;;
        rich) flags="$flags --rich" ;;
        richbad) flags="$flags --rich --bad" ;;
        esac
        if ! "$GEN" --seed "$seed" --out "$d" $flags --records $((200 + seed % 7 * 100)) 2>"$w/gen.$mode.err"; then
            check "$mode generator" false
            continue
        fi
        cd "$d" || exit 2
        cw=e
        case $mode in *bad) cw=w ;; esac
        # mmvt's Writer as BCF
        bcftools view --no-version -Ou raw.vcf -o v.u.bcf 2>/dev/null
        bcftools view --no-version -Ob raw.vcf -o v.b.bcf 2>/dev/null
        check "$mode writer BCF = bcftools view -Ou" samez raw.bcf v.u.bcf
        bcftools norm -f ref.fa --no-version -c $cw -Ou raw.vcf -o wn.u.bcf 2>/dev/null
        check "$mode writer BCF with reference = bcftools norm -c $cw -Ou" samez norm.bcf wn.u.bcf

        for c in e w x wx c C wc xC; do
            o=${c//C/U}
            bcftools norm -f ref.fa --no-version -c $c v.b.bcf >b.$o.vcf 2>b.$o.err
            bs=$?
            mmvt norm -f ref.fa --no-provenance -c $c -j 1 v.b.bcf >m.$o.vcf 2>m.$o.err
            ms=$?
            check "$mode BCF in -c $c exit status (bcftools $bs, mmvt $ms)" both $bs $ms
            [ $bs -eq 0 ] && [ $ms -eq 0 ] || continue
            check "$mode BCF in -c $c" same b.$o.vcf m.$o.vcf
            check "$mode BCF in -c $c counts" counts b.$o.err m.$o.err
            mmvt norm -q -f ref.fa --no-provenance -c $c -j 4 --chunk-bytes 4096 v.u.bcf >m4.vcf 2>/dev/null
            check "$mode BCF -Ou in -c $c -j 4" same b.$o.vcf m4.vcf
            # BCF out
            bcftools norm -f ref.fa --no-version -c $c -Ou v.b.bcf -o b.$o.u.bcf 2>/dev/null
            mmvt norm -q -f ref.fa --no-provenance -c $c -Ou -j 2 v.b.bcf -o m.$o.u.bcf 2>/dev/null
            check "$mode BCF in -c $c -O u" same b.$o.u.bcf m.$o.u.bcf
            bcftools norm -f ref.fa --no-version -c $c -Ob v.u.bcf -o b.$o.b.bcf 2>/dev/null
            mmvt norm -q -f ref.fa --no-provenance -c $c -Ob -j 3 --chunk-bytes 4096 v.u.bcf -o m.$o.b.bcf 2>/dev/null
            check "$mode BCF in -c $c -O b (gzip -dc)" samez b.$o.b.bcf m.$o.b.bcf
            checkz "$mode BCF in -c $c -O b" same b.$o.b.bcf m.$o.b.bcf
            bcftools view --no-version m.$o.b.bcf >rt.vcf 2>/dev/null
            check "$mode bcftools reads mmvt's -O b (-c $c)" same rt.vcf b.$o.vcf
            # VCF in, BCF out
            bcftools norm -f ref.fa --no-version -c $c -Ou raw.vcf -o bv.u.bcf 2>/dev/null
            bvs=$?
            mmvt norm -q -f ref.fa --no-provenance -c $c -Ou -j 2 --chunk-bytes 4096 raw.vcf -o mv.u.bcf 2>/dev/null
            mvs=$?
            check "$mode VCF in -c $c -O u exit status (bcftools $bvs, mmvt $mvs)" both $bvs $mvs
            [ $bvs -eq 0 ] && [ $mvs -eq 0 ] && check "$mode VCF in -c $c -O u" same bv.u.bcf mv.u.bcf
        done
        mmvt norm -q -f ref.fa --no-provenance -c $cw <v.b.bcf >stdin.vcf 2>/dev/null
        check "$mode BCF on stdin" same stdin.vcf b.$cw.vcf
        for win in 0 10 50; do
            bcftools norm -f ref.fa --no-version -c $cw -w $win v.b.bcf >bw.vcf 2>/dev/null
            mmvt norm -q -f ref.fa --no-provenance -c $cw -w $win -j 3 --chunk-bytes 4096 v.u.bcf >mw.vcf 2>/dev/null
            check "$mode BCF in -c $cw -w $win" same bw.vcf mw.vcf
            bcftools norm -f ref.fa --no-version -c $cw -w $win -Ou v.b.bcf -o bw.u.bcf 2>/dev/null
            mmvt norm -q -f ref.fa --no-provenance -c $cw -w $win -j 3 --chunk-bytes 4096 -Ou v.u.bcf -o mw.u.bcf 2>/dev/null
            check "$mode BCF in -c $cw -w $win -O u" same bw.u.bcf mw.u.bcf
        done
        # the VCF path on the rich sets, through the VCF htslib writes
        if [ "${mode#rich}" != "$mode" ]; then
            bcftools view --no-version v.b.bcf >canon.vcf
            for c in $cw ${cw}c; do
                bcftools norm -f ref.fa --no-version -c $c canon.vcf >bc.vcf 2>/dev/null
                bs=$?
                mmvt norm -q -f ref.fa --no-provenance -c $c -j 2 --chunk-bytes 4096 canon.vcf >mc.vcf 2>/dev/null
                ms=$?
                check "$mode VCF from BCF -c $c exit status (bcftools $bs, mmvt $ms)" both $bs $ms
                [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode VCF from BCF -c $c" same bc.vcf mc.vcf
            done
        fi
        # the rich sets again as VCFv4.4 (GT phasing read and written the
        # 4.4 way), through BCF: htslib can't read some GTs it writes as
        # 4.4 VCF text, so the VCF path is left out
        if [ "${mode#rich}" != "$mode" ]; then
            sed '1s/^##fileformat=VCFv4.3$/##fileformat=VCFv4.4/' raw.vcf >v44.vcf
            bcftools view --no-version -Ob v44.vcf -o v44.bcf 2>/dev/null
            bcftools view --no-version -Ou v44.vcf -o bv44.u.bcf 2>/dev/null
            mmvt view --quiet --no-provenance -Ou -j 2 --chunk-bytes 4096 v44.vcf -o mv44.u.bcf 2>/dev/null
            check "$mode 4.4 view VCF to BCF -O u" same bv44.u.bcf mv44.u.bcf
            bcftools view --no-version v44.bcf >b44.vcf 2>/dev/null
            mmvt view --quiet --no-provenance -j 3 --chunk-bytes 4096 v44.bcf >m44.vcf 2>/dev/null
            check "$mode 4.4 view BCF to VCF" same b44.vcf m44.vcf
            for c in $cw ${cw}c; do
                bcftools norm -f ref.fa --no-version -c $c v44.bcf >b44.vcf 2>/dev/null
                bs=$?
                mmvt norm -q -f ref.fa --no-provenance -c $c -j 3 --chunk-bytes 4096 v44.bcf >m44.vcf 2>/dev/null
                ms=$?
                check "$mode 4.4 BCF in -c $c exit status (bcftools $bs, mmvt $ms)" both $bs $ms
                [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode 4.4 BCF in -c $c" same b44.vcf m44.vcf
                bcftools norm -f ref.fa --no-version -c $c -Ou v44.bcf -o b44.u.bcf 2>/dev/null
                mmvt norm -q -f ref.fa --no-provenance -c $c -Ou -j 2 v44.bcf -o m44.u.bcf 2>/dev/null
                [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode 4.4 BCF in -c $c -O u" same b44.u.bcf m44.u.bcf
                bcftools norm -f ref.fa --no-version -c $c -Ou v44.vcf -o b44v.u.bcf 2>/dev/null
                bs=$?
                mmvt norm -q -f ref.fa --no-provenance -c $c -Ou -j 2 v44.vcf -o m44v.u.bcf 2>/dev/null
                ms=$?
                check "$mode 4.4 VCF in -c $c -O u exit status (bcftools $bs, mmvt $ms)" both $bs $ms
                [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode 4.4 VCF in -c $c -O u" same b44v.u.bcf m44v.u.bcf
            done
        fi
        # mmvt view
        bcftools view --no-version raw.vcf >bview.vcf 2>/dev/null
        bs=$?
        mmvt view --quiet --no-provenance -j 2 --chunk-bytes 4096 raw.vcf >mview.vcf 2>/dev/null
        ms=$?
        check "$mode view VCF to VCF exit status (bcftools $bs, mmvt $ms)" both $bs $ms
        [ $bs -eq 0 ] && [ $ms -eq 0 ] && check "$mode view VCF to VCF" same bview.vcf mview.vcf
        mmvt view --quiet --no-provenance -Ou raw.vcf -o mview.u.bcf 2>/dev/null
        check "$mode view VCF to BCF -O u" same v.u.bcf mview.u.bcf
        mmvt view --quiet --no-provenance -Ob -j 3 raw.vcf -o mview.b.bcf 2>/dev/null
        checkz "$mode view VCF to BCF -O b" same v.b.bcf mview.b.bcf
        bcftools view --no-version v.b.bcf >bview2.vcf 2>/dev/null
        mmvt view --quiet --no-provenance -j 3 --chunk-bytes 4096 v.b.bcf >mview2.vcf 2>/dev/null
        check "$mode view BCF to VCF" same bview2.vcf mview2.vcf
        bcftools view --no-version -Ou v.b.bcf -o bview2.u.bcf 2>/dev/null
        mmvt view --quiet --no-provenance -Ou v.b.bcf -o mview2.u.bcf 2>/dev/null
        check "$mode view BCF to BCF -O u" same bview2.u.bcf mview2.u.bcf
        cd "$w" || exit 2
    done
    if [ $keep = 1 ] && [ "${KEEP:-0}" = 1 ]; then
        echo "kept $w"
    else
        rm -rf "$w"
    fi
done
echo "$n checks, $bad differ ($nz compressed checks, $badz differ) (seeds $first-$last)"
[ $bad = 0 ]
