set -eu
export OPENBLAS_NUM_THREADS=1
for file in determinant inverse lattice cross; do
  python3 -B "$file.py"
done
python3 -B check.py
