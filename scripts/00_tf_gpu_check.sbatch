#!/bin/bash
#SBATCH --job-name=tf_gpu_check
#SBATCH --partition=GPU
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# Step 0: does the image's TensorFlow see the GPU and run cuDNN on it?
# Submit after the pull: scripts/submit.sh --dependency=afterok:<pull job> scripts/00_tf_gpu_check.sbatch
set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/lib.sh"

echo "host: $(hostname)  job: $SLURM_JOB_ID  CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader
echo "image: $SIF"
in_image python - <<'EOF'
import time
import tensorflow as tf
print("tensorflow", tf.__version__)
info = tf.sysconfig.get_build_info()
print("built for CUDA", info.get("cuda_version"), "and cuDNN", info.get("cudnn_version"))
gpus = tf.config.list_physical_devices("GPU")
print("GPUs seen:", gpus)
if not gpus:
    raise SystemExit("FAIL: TensorFlow sees no GPU")
print(tf.config.experimental.get_device_details(gpus[0]))
with tf.device("/GPU:0"):
    a = tf.random.normal((4096, 4096))
    t = time.time(); c = tf.matmul(a, a); c.numpy()
    print(f"matmul 4096x4096 on GPU: ok ({time.time() - t:.2f} s, includes start-up)")
    x = tf.random.normal((64, 2114, 4))           # a ChromBPNet-sized input batch (2114 bp one-hot)
    y = tf.keras.layers.Conv1D(512, 21, dilation_rate=2)(x)
    print("cuDNN Conv1D on GPU: ok, output", tuple(y.shape), "on", y.device)
print("PASS")
EOF
in_image chrombpnet --help | awk 'NR <= 20'   # not head: with pipefail its SIGPIPE would fail the job
