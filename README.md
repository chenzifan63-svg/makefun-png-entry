# Fivefold PNG

A deterministic, dependency-free PNG compressor for make.fun's PNG Squeeze competition.
The encoder evaluates lossless RGB, grayscale, keyed transparency, and several palette
orderings when applicable. Five PNG predictors compete both as global filters and in
mixed families, followed by a staged search over zlib compression parameters. All
color decisions include alpha and preserve RGB even under alpha zero.

On Node 22.18+ run `node main.ts`. The tournament invokes the same entrypoint with
input instances under `/input` and reads PNG outputs under `/output`. For local
verification, point `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` to absolute paths.
No dependencies or build step are needed.
