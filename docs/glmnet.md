# Rebuild glmnet on Apple silicon

We recompiled the [glmnet MATLAB interface](https://github.com/junyangq/glmnet-matlab) and Fortran solver in double precision. The original Intel Mac binary converted Gaussian solver inputs to single precision. The included `glmnetMex.mexmaca64` targets Apple silicon. Other platforms require a compatible build.

With GNU Fortran and the Xcode Command Line Tools installed, run this command in a terminal from the repository root. Adjust the MATLAB path as needed.

```sh
bash external/build_glmnet_macos.sh /Applications/MATLAB_R2025b.app
```

The [build script](../external/build_glmnet_macos.sh) adapts the gateway’s argument handling and vectorizes four dot products in the dense Gaussian solver (`elnet2`) using OpenMP SIMD. This can change the order of summation. The script works on temporary copies of the Fortran files and leaves the sparse solver’s source unchanged.
