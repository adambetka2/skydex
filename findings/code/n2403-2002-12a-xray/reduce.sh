#!/usr/bin/env bash
# Run in the follow-up directory with SAS_DIR pointing to configured XMM SAS 22.1.
set -eo pipefail
: "${SAS_DIR:?Set SAS_DIR to the unpacked SAS directory}"
manifest=$PWD/sas-inputs.txt
mkdir -p sas/{cal,odf,work}
cd sas
base=https://heasarc.gsfc.nasa.gov/FTP/xmm/data
while read -r hash file; do
    if ! test -s "$file"; then
        case "$file" in
            cal/*) curl --retry 3 -fsSL "$base/CCF/${file#cal/}" > "$file.part" ;;
            *SUM.ASC) curl --retry 3 -fsSL "$base/rev0/0301860301/ODF/${file#odf/}" > "$file.part" ;;
            odf/*) curl --retry 3 -fsSL "$base/rev0/0301860301/ODF/${file#odf/}.gz" | gzip -dc > "$file.part" ;;
        esac
        mv "$file.part" "$file"
    fi
done < "$manifest"
sha256sum --quiet -c "$manifest"
export SAS_PATH="$SAS_DIR" PATH="$SAS_DIR/bin:$PATH" PERL5LIB="$SAS_DIR/lib/perl5"
export LD_LIBRARY_PATH="$SAS_DIR/lib:$SAS_DIR/libextra${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export SAS_CCFPATH="$PWD/cal" SAS_ODF="$PWD/odf"
export SAS_RAND_SEED=1069
cd work
sasversion
cifbuild
export SAS_CCF="$PWD/ccf.cif"
odfingest
export SAS_ODF="$PWD/1069_0301860301_SCX00000SUM.SAS" SAS_VERBOSITY=4
emproc >emproc.log 2>&1
test -s 1069_0301860301_EMOS1_S001_ImagingEvts.ds
test -s 1069_0301860301_EMOS2_S002_ImagingEvts.ds

# Cross-check the Python aperture counts with SAS event selection on the same calibrated data.
for i in 1 2; do
    f=1069_0301860301_EMOS${i}_S00${i}_ImagingEvts.ds
    evselect table="$f:EVENTS" withrateset=yes rateset="rate$i.fits" maketimecolumn=yes makeratecolumn=yes timebinsize=100 expression='(FLAG==0)&&(PATTERN==0)&&(PI in [10001:12000])' >rate$i.log 2>&1
    tabgtigen table=rate$i.fits:RATE expression='RATE<0.35' gtiset=quiet$i.fits >gti$i.log 2>&1
    for r in 'circle(22440.87878,24680.23723,300)' 'annulus(22440.87878,24680.23723,500,800)'; do
        evselect table="$f:EVENTS" withfilteredset=yes filteredset=checked.fits keepfilteroutput=yes expression="(FLAG==0)&&(PATTERN<=12)&&(PI in [201:500])&&gti(quiet$i.fits,TIME)&&((X,Y) IN $r)" >evt$i.log 2>&1
        grep -i 'selected .*rows' evt$i.log | tail -1
    done
done
