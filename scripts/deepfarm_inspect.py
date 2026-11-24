"""Step 4, DeepFARM baseline: look inside the downloaded DeepFARM model before using it.

The .h5 file comes from the internet, so its layer list is read from the file's JSON first: a Keras Lambda layer would
carry Python code, and the model is only loaded if there is none. Then it is loaded without its optimiser
(compile=False) and run on one all-zero input to check the input and output shapes.

Usage (ChromBPNet image, isolated mode): python -I deepfarm_inspect.py <salmon_DanQ.h5> <colnames.txt>
"""
import json
import sys

import h5py

path, colnames = sys.argv[1], sys.argv[2]
with h5py.File(path, "r") as f:
    attrs = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in f.attrs.items()}
    print("file attributes:", {k: v for k, v in attrs.items() if k not in ("model_config", "training_config")})
    config = json.loads(attrs["model_config"])
layers = config["config"]["layers"]
for layer in layers:
    c = layer["config"]
    print(f"  {layer['class_name']:<20} {c.get('name', '')}", {k: c[k] for k in ("batch_input_shape", "filters", "kernel_size",
          "pool_size", "units", "rate", "activation", "return_sequences") if k in c})
classes = {layer["class_name"] for layer in layers}
if "Lambda" in classes:
    sys.exit("refusing to load: the model has a Lambda layer (Python code)")

import numpy as np  # noqa: E402
import tensorflow as tf  # noqa: E402

model = tf.keras.models.load_model(path, compile=False)
print("loaded with TensorFlow", tf.__version__, "; input", model.input_shape, "; output", model.output_shape)
n_cols = sum(1 for line in open(colnames) if line.strip())
print("output columns in", colnames, ":", n_cols)
if model.output_shape[-1] != n_cols:
    sys.exit("the model's outputs and the column names differ in number")
p = model.predict(np.zeros((1,) + tuple(model.input_shape[1:]), dtype="float32"), verbose=0)
print("all-zero input: outputs from", float(p.min()), "to", float(p.max()))
