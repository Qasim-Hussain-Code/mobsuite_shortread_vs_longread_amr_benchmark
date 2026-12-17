d=/mnt/e/conda_envs_amrbench/_lntest; rm -rf $d; mkdir -p $d && cd $d && echo x > a.txt && ln -s a.txt b.txt && ls -la && cat b.txt; mount | grep ' /mnt/e '
