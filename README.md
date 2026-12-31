# BO-SK: A Matrix Eigenvalue Solver for Multispecies Plasmas with Subtracted-Kappa and Subtracted-Maxwellian Distributions (MATLAB Version)

**Version 0.1.0**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25708434.svg)](https://doi.org/10.5281/zenodo.25708434)

## Overview

BO-SK is a non-iterative matrix eigenvalue solver for calculating dispersion relations and growth rates in multispecies plasmas with subtracted-Kappa (SK), subtracted-Maxwellian (SM), and mixed SK-SM velocity distributions.

The current implementation supports parallel ($\mathbf{k}\parallel\mathbf{B}\_0$) and perpendicular ($\mathbf{k}\perp\mathbf{B}\_0$) propagation, including anisotropic and drifting particle populations. Extension to oblique propagation is planned.

For SK components, BO-SK uses exact rational representations of the Kappa-modified plasma dispersion functions, while SM components are treated using Padé approximations of the standard plasma dispersion function. These representations yield a linear matrix eigenvalue problem for the Vlasov-Maxwell system, from which multiple damped and unstable modes can be obtained simultaneously without iterative root searches.

A Julia implementation of BO-SK is also available in the [BOSK.jl repository](https://github.com/baiweiphys/BOSK.jl).

## Benchmark Cases

- Parallel Landau damping
- Firehose instability
- Electromagnetic ion cyclotron (EMIC) instability
- Multispecies beam instability
- Perpendicular Bernstein waves

## Requirements

- MATLAB (tested with R2024a)

## How to Run

1. Navigate to a benchmark directory under `examples/`.
2. Edit `bosk.in` to set the input parameters.
3. Run `main_bosk.m` in MATLAB.

The calculated results are saved in the `output/` directory of each benchmark case.

## Reference  
```bibtex
@misc{bai2026lineareigenmodeframeworkparallel,
      title={A Linear Eigenmode Framework for Parallel and Perpendicular Wave Dispersion in Multispecies Plasmas with Subtracted-Kappa and Subtracted-Maxwellian Distributions}, 
      author={Wei Bai and Huasheng Xie},
      year={2026},
      eprint={2612.47958},
      archivePrefix={arXiv},
      primaryClass={physics.plasm-ph},
      url={https://arxiv.org/abs/2612.47958}, 
}
```


## Authors

**Wei Bai**

Email: [baiwei12@mail.ustc.edu.cn](mailto\:baiwei12@mail.ustc.edu.cn); [baiweiphys@gmail.com](mailto\:baiweiphys@gmail.com)

**Huasheng Xie**

Email: [huashengxie@gmail.com](mailto\:huashengxie@gmail.com)

## License

BSD 3-Clause License. See [LICENSE](LICENSE).
