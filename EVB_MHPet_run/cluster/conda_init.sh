# Source this file (do not run it): makes `conda` available whatever the cluster calls it, without activating anything.
# Order: conda already on PATH -> module names (CONDA_MODULE first, then common ones) -> CONDA_SH=/path/to/etc/profile.d/conda.sh -> usual install folders.
# Set once in your shell or in ~/.bashrc if needed:   export CONDA_MODULE=<name from `module avail conda`>     or     export CONDA_SH=$HOME/miniconda3/etc/profile.d/conda.sh
_had_u=0; case "$-" in *u*) _had_u=1; set +u;; esac
if ! command -v conda >/dev/null 2>&1; then
  if [ -n "${CONDA_SH:-}" ] && [ -f "$CONDA_SH" ]; then . "$CONDA_SH"; fi
fi
if ! command -v conda >/dev/null 2>&1 && command -v module >/dev/null 2>&1; then
  for _m in ${CONDA_MODULE:-} conda/miniconda3 miniconda3 Miniconda3 anaconda3 Anaconda3 miniforge mambaforge conda; do
    module load "$_m" >/dev/null 2>&1 && command -v conda >/dev/null 2>&1 && { echo "conda from module $_m"; break; }
  done
fi
if ! command -v conda >/dev/null 2>&1; then
  for _d in "$HOME/miniconda3" "$HOME/anaconda3" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/.conda" /opt/conda /opt/miniconda3 /opt/anaconda3 /usr/local/miniconda3; do
    [ -f "$_d/etc/profile.d/conda.sh" ] && { . "$_d/etc/profile.d/conda.sh"; echo "conda from $_d"; break; }
  done
fi
if ! command -v conda >/dev/null 2>&1; then
  echo "ERROR: conda not found. Find it with: module avail conda ; which -a conda python ; ls ~ | grep -i conda   then  export CONDA_MODULE=<module>  or  export CONDA_SH=<path>/etc/profile.d/conda.sh" >&2
  [ "$_had_u" = 1 ] && set -u; return 1 2>/dev/null || exit 1
fi
. "$(conda info --base)/etc/profile.d/conda.sh"
[ "$_had_u" = 1 ] && set -u
true
