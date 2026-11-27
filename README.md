# Fivefold PNG
A deterministic screenshot compressor for Node 22.18+ with no package dependencies, generated tables, external executables, clock or network use.

1. Decode five incoming RGBA8 PNG filter types without discarding hidden color. Consider exact grayscale, truecolor, RGBA, color-key transparency and lossless indexed palette orders.
2. Construct the five standard PNG filters and five row-adaptive choices. A distributed sample ranks each color representation’s contenders before measuring full-image sizes. For the leading representation, add a dictionary-aware row chooser for non-indexed images and let 12-row regions independently select a coherent filter strategy.
3. The original RFC 1951 encoder probes ten prefix lengths in a 32 KiB window and verifies match bytes. Entropy-guided splitting localizes dynamic Huffman tables. A backward minimum-cost parse balances literals, lengths and distances; streams below 1.5 MB get an additional first-pass optimization. Compare the compressed alternatives, retaining native DEFLATE as a fallback.

Run `node main.ts` with `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` set for local use. Without overrides the directories are `/input` and `/output`. Each `iNNN` input directory supplies its `image.png`; the output has the same shape. The whole batch is processed sequentially and all search budgets are deterministic.
