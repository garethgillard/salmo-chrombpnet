#!/bin/bash
# Step 0: print the software versions inside the ChromBPNet image. Runs inside the container:
#   apptainer exec <sif> bash scripts/00_image_versions.sh
set -uo pipefail
grep PRETTY_NAME /etc/os-release
echo "python: $(python --version 2>&1) at $(command -v python)"
python - <<'EOF'
import importlib.metadata as md
for p in ["chrombpnet", "tensorflow", "tensorflow-gpu", "keras", "numpy", "pandas", "pyfaidx", "pybigwig",
          "pysam", "h5py", "modisco-lite", "deepdish", "tensorflow-probability"]:
    try:
        print(f"{p}: {md.version(p)}")
    except md.PackageNotFoundError:
        pass
EOF
for t in samtools bedtools bedGraphToBigWig macs2 meme tomtom; do
  printf '%s: ' "$t"
  if command -v "$t" >/dev/null; then
    case $t in
      samtools) samtools --version | head -1 ;;
      bedtools) bedtools --version ;;
      macs2) macs2 --version 2>&1 ;;
      meme) meme -version 2>&1 ;;
      *) echo "found at $(command -v "$t")" ;;
    esac
  else echo "not found"; fi
done
python - <<'EOF' 2>&1 | grep -v -E 'dso_loader|cuda_driver|stream_executor|libcuda|cudart_stub|cuInit'
import tensorflow as tf
print("tensorflow built with CUDA:", tf.test.is_built_with_cuda())
info = tf.sysconfig.get_build_info()
print("tensorflow built for CUDA", info.get("cuda_version"), "and cuDNN", info.get("cudnn_version"))
print("tensorflow CPU test (2x2 matmul):", tf.matmul([[1.0, 2.0], [3.0, 4.0]], [[1.0], [1.0]]).numpy().ravel().tolist())
EOF
echo "CUDA in image: $(cat /usr/local/cuda/version.txt 2>/dev/null || ls -d /usr/local/cuda* 2>/dev/null | tr '\n' ' ')"
echo "cuDNN in image: $(ls /usr/lib/x86_64-linux-gnu/libcudnn.so.* /usr/local/cuda/lib64/libcudnn.so.* 2>/dev/null | tr '\n' ' ')"
printf 'chrombpnet CLI: '; command -v chrombpnet || echo "not found"
