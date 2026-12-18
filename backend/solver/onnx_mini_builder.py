"""Zero-dependency pure-Python ONNX opset-17 ModelProto builder.

Generates spec-compliant ONNX IR-8 / opset-17 binary ``.onnx`` models
(linear ``MatMul + Add`` and multi-layer ``MatMul + Add + Relu`` MLPs with
dynamic batch dimension ``N``) directly via standard protobuf wire encoding.
Works on any Python version (including Python 3.14) without requiring ``onnx``
or ``torch`` wheels.
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence, Tuple, Union
import numpy as np


def _varint(val: int) -> bytes:
    if val < 0:
        val &= (1 << 64) - 1
    out = bytearray()
    while True:
        b = val & 0x7F
        val >>= 7
        if val:
            out.append(b | 0x80)
        else:
            out.append(b)
            break
    return bytes(out)


def _field_varint(field_num: int, val: int) -> bytes:
    return _varint((field_num << 3) | 0) + _varint(val)


def _field_bytes(field_num: int, data: bytes) -> bytes:
    return _varint((field_num << 3) | 2) + _varint(len(data)) + data


def _field_str(field_num: int, text: str) -> bytes:
    return _field_bytes(field_num, text.encode("utf-8"))


def _encode_tensor_proto(name: str, arr: np.ndarray) -> bytes:
    a = np.ascontiguousarray(arr, dtype=np.float32)
    parts = bytearray()
    for d in a.shape:
        parts += _field_varint(1, int(d))  # dims
    parts += _field_varint(2, 1)  # data_type = FLOAT (1)
    parts += _field_str(8, name)  # name
    parts += _field_bytes(9, a.tobytes())  # raw_data (little-endian float32)
    return bytes(parts)


def _encode_value_info(name: str, dims: Sequence[Union[int, str]]) -> bytes:
    shape_parts = bytearray()
    for d in dims:
        if isinstance(d, str):
            dim_msg = _field_str(2, d)  # dim_param (symbolic batch dim)
        else:
            dim_msg = _field_varint(1, int(d))  # dim_value
        shape_parts += _field_bytes(1, dim_msg)
    tensor_type = _field_varint(1, 1) + _field_bytes(2, bytes(shape_parts))  # elem_type=FLOAT
    type_proto = _field_bytes(1, tensor_type)
    return _field_str(1, name) + _field_bytes(2, type_proto)


def _encode_node(
    op_type: str,
    inputs: Sequence[str],
    outputs: Sequence[str],
    name: str,
) -> bytes:
    parts = bytearray()
    for inp in inputs:
        parts += _field_str(1, inp)
    for out in outputs:
        parts += _field_str(2, out)
    parts += _field_str(3, name)
    parts += _field_str(4, op_type)
    return bytes(parts)


def build_mlp_onnx_bytes(
    layers: Sequence[Tuple[np.ndarray, np.ndarray]],
    input_name: str = "input",
    output_name: str = "output",
    graph_name: str = "cfd_mlp",
    opset_version: int = 17,
) -> bytes:
    """Serialize a feed-forward MLP ``[(W0, b0), (W1, b1), ...]`` to ONNX bytes.

    Each layer applies ``Y = X @ W_k + b_k``, followed by ``Relu`` on every
    hidden layer (all layers except the final one). Input shape is ``[N, F_in]``
    and output shape is ``[N, F_out]`` with dynamic batch dimension ``N``.
    """
    if not layers:
        raise ValueError("layers must contain at least one (W, b) pair")

    nodes = bytearray()
    initializers = bytearray()
    curr = input_name
    n_in = int(np.asarray(layers[0][0]).shape[0])
    n_out = int(np.asarray(layers[-1][0]).shape[1])

    for idx, (w_raw, b_raw) in enumerate(layers):
        w = np.ascontiguousarray(w_raw, dtype=np.float32)
        b = np.ascontiguousarray(b_raw, dtype=np.float32)
        if w.ndim != 2:
            raise ValueError(f"Layer {idx} weight must be 2D, got {w.shape}")
        if b.ndim != 1 or b.shape[0] != w.shape[1]:
            raise ValueError(f"Layer {idx} bias shape {b.shape} incompatible with W {w.shape}")

        w_name = f"W_{idx}"
        b_name = f"b_{idx}"
        mm_out = f"mm_{idx}"
        is_last = idx == len(layers) - 1
        add_out = output_name if is_last else f"add_{idx}"

        initializers += _field_bytes(5, _encode_tensor_proto(w_name, w))
        initializers += _field_bytes(5, _encode_tensor_proto(b_name, b))

        nodes += _field_bytes(1, _encode_node("MatMul", [curr, w_name], [mm_out], f"matmul_{idx}"))
        nodes += _field_bytes(1, _encode_node("Add", [mm_out, b_name], [add_out], f"add_{idx}"))

        if not is_last:
            act_out = f"relu_{idx}"
            nodes += _field_bytes(1, _encode_node("Relu", [add_out], [act_out], f"relu_{idx}"))
            curr = act_out
        else:
            curr = add_out

    graph = bytearray()
    graph += nodes
    graph += _field_str(2, graph_name)
    graph += initializers
    graph += _field_bytes(11, _encode_value_info(input_name, ["N", n_in]))
    graph += _field_bytes(12, _encode_value_info(output_name, ["N", n_out]))

    opset = _field_str(1, "") + _field_varint(2, opset_version)
    model = bytearray()
    model += _field_varint(1, 8)  # ir_version = 8
    model += _field_str(2, "CFDSolver")
    model += _field_bytes(7, bytes(graph))
    model += _field_bytes(8, opset)
    return bytes(model)


def write_linear_onnx_model(
    path: Union[str, Path],
    weight: np.ndarray,
    bias: np.ndarray,
    graph_name: str = "cfd_linear",
) -> Path:
    """Write a single-layer linear ``Y = X @ W + b`` ONNX opset-17 model to disk."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(build_mlp_onnx_bytes([(weight, bias)], graph_name=graph_name))
    return p


def write_mlp_onnx_model(
    path: Union[str, Path],
    layers: Sequence[Tuple[np.ndarray, np.ndarray]],
    graph_name: str = "cfd_mlp",
) -> Path:
    """Write a multi-layer ReLU MLP ONNX opset-17 model to disk."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(build_mlp_onnx_bytes(layers, graph_name=graph_name))
    return p
