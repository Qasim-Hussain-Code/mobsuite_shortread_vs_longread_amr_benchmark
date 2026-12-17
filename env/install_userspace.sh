#!/bin/bash
# tools under E:, no conda and no sudo
# usage: run it inside WSL, bash env/install_userspace.sh
set -euo pipefail
U=/mnt/e/conda_envs_amrbench/userspace
ROOT=/mnt/e/mobsuite_shortread_vs_longread_amr_benchmark
mkdir -p $U/bin $U/src
cd $U/src

################## minimap2 and mash ##################
# static release builds
if [ ! -x $U/bin/minimap2 ]; then
  curl -sSLf -o minimap2.tar.bz2 https://github.com/lh3/minimap2/releases/download/v2.28/minimap2-2.28_x64-linux.tar.bz2
  tar -xjf minimap2.tar.bz2
  cp minimap2-2.28_x64-linux/minimap2 $U/bin/
fi
if [ ! -x $U/bin/mash ]; then
  curl -sSLf -o mash.tar https://github.com/marbl/Mash/releases/download/v2.3/mash-Linux64-v2.3.tar
  tar -xf mash.tar
  cp mash-Linux64-v2.3/mash $U/bin/
fi

################## amrfinderplus ##################
# ready made binaries
AMRV=4.0.23
if [ ! -x $U/amrfinder/amrfinder ]; then
  mkdir -p $U/amrfinder
  curl -sSLf -o amrfinder.tar.gz https://github.com/ncbi/amr/releases/download/amrfinder_v$AMRV/amrfinder_binaries_v$AMRV.tar.gz
  # stxtyper is a symlink, skip it
  tar -xzf amrfinder.tar.gz -C $U/amrfinder --exclude=stxtyper
fi

################## mob-suite ##################
# plain folder, venv needs a symlink
rm -rf $U/py
if [ ! -d $U/pip/pip ]; then
  curl -sSLf -o get-pip.py https://bootstrap.pypa.io/get-pip.py
  python3 get-pip.py -q --target $U/pip --break-system-packages
fi
PYTHONPATH=$U/pip python3 -m pip install -q --target $U/pylib --break-system-packages \
  "mob_suite==3.1.9" "pandas<3" 2>&1 | tail -15 || true

export PYTHONPATH=$U/pylib
export PATH=$U/bin:$U/amrfinder:$U/pylib/bin:$PATH
echo "--- versions"
minimap2 --version; mash --version; amrfinder --version || true
mob_typer --version || true
PYTHONPATH=$U/pip python3 -m pip freeze --path $U/pylib > $ROOT/env/userspace_pip_freeze.txt
echo USERSPACE_STEP1_DONE

# pip --target drops the console scripts
for t in mob_init mob_recon mob_typer mob_cluster; do
  printf '#!/bin/bash\nexport PYTHONPATH=%s/pylib\nexec python3 -c "import sys; from mob_suite.%s import main; sys.argv[0]=\\"%s\\"; sys.exit(main())" "$@"\n' $U $t $t > $U/bin/$t
  chmod +x $U/bin/$t
done

# the ete3 wheel builds empty here
# copy the source, it is pure python
cd $U/src && mkdir -p ete && cd ete
[ -f ete3-3.1.3.tar.gz ] || PYTHONPATH=$U/pip python3 -m pip download -q --no-deps --no-binary :all: ete3==3.1.3 -d .
tar -xzf ete3-3.1.3.tar.gz
rm -rf $U/pylib/ete3 && cp -r ete3-3.1.3/ete3 $U/pylib/ete3
# ete3 imports cgi, gone since python 3.13
PYTHONPATH=$U/pip python3 -m pip install -q --target $U/pylib --break-system-packages --no-deps legacy-cgi

################## amrfinder databases ##################
# index them as amrfinder_update does
AD=$U/amrfinder/data/2025-07-16.1
( cd $AD
  makeblastdb -in AMRProt.fa -dbtype prot > /dev/null
  makeblastdb -in AMR_CDS.fa -dbtype nucl > /dev/null
  for f in AMR_DNA-*.fa; do makeblastdb -in $f -dbtype nucl > /dev/null; done )
# the wrapper passes -d
printf '#!/bin/bash\nexec %s/amrfinder/amrfinder -d %s "$@"\n' $U $AD > $U/bin/amrfinder
chmod +x $U/bin/amrfinder

# mob-suite 3.1.9 wants an old pandas
# the only break is this keyword rename
sed -i "s/line_terminator=/lineterminator=/g" $U/pylib/mob_suite/wrappers/__init__.py $U/pylib/mob_suite/utils.py
