# Vendored Efficient-KAN

Package: efficient-kan
Version: 0.1.0
License: MIT
Copyright: (c) 2024 Huangqi Cao

## Provenance

The original Python source files were copied from the installed
efficient-kan 0.1.0 distribution in the project's original
fastani environment on 2026-12-09.

The source files are preserved unchanged.

## Files

- __init__.py
- kan.py
- LICENSE

## Purpose

This vendored copy is used to reproduce and evaluate the original
Efficient-KAN implementation alongside the PyKAN and MLP models.

It avoids installing a separate Efficient-KAN distribution into
the PyKAN environment.

## Compatibility note

The original distribution metadata specifies torch>=2.3.0.
Compatibility with the project's PyTorch 2.2.2 environment must
be verified through import, model reconstruction and checkpoint
loading tests before final evaluation.
