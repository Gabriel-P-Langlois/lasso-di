#!/bin/bash
# Rebuild the bundled MATLAB gateway for Apple silicon.
# Usage: bash build_glmnet_macos.sh /Applications/MATLAB_R2025b.app
# Requires the Xcode command line tools and GNU Fortran (brew install gcc).
set -eu
cd "$(dirname "$0")/glmnet-matlab-master"
matlab=${1:?Supply the absolute path to the MATLAB application}
fc=${FC:-gfortran}
if [[ $(uname -m) != arm64 || ! -d "$matlab/bin/maca64" ]]; then
    echo "Use native Apple silicon tools and MATLAB." >&2
    exit 1
fi
work=$(mktemp -d "${TMPDIR:-/tmp}/glmnet.XXXXXXXX")
trap 'rm -rf "$work"' EXIT

# Adapt the old gateway in a temporary file. intr is an integer flag.
# The four copy routines take arrays, including for a single value.
awk '
/^      real parm,flmin,thr, intr$/ {
    print "      real parm,flmin,thr,rbuf(1)"
    print "      integer intr,ibuf(1)"
    next
}
/call get(real|integer)\(temp_pr,[a-z0-9_]+,1\)/ {
    split($0,parts,",")
    buf = ($0 ~ /getreal/) ? "rbuf" : "ibuf"
    sub("," parts[2] ",1", "," buf ",1")
    print
    print "         " parts[2] " = " buf "(1)"
    next
}
/call put(real|integer)\([a-z0-9_]+,temp_pr,1\)/ {
    sub(/\(/, "((/")
    sub(/,temp_pr/, "/),temp_pr")
}
{print}
' glmnetMex.F > "$work/glmnetMex.F"

# Vectorize the four dense dot products in elnet2. SIMD partial sums
# can change the order of addition. Keep the sparse solver unchanged.
awk '
/^      subroutine / {dense = ($2 ~ /^elnet2\(/)}
dense && /^      integer ju\(/ {print "      double precision dense_dot"}
dense {count += sub(/dot_product\(y,x\(:,/, "dense_dot(no,y,x(:,")}
{print}
END {if (count != 4) exit 1}
' GLMnet.f > "$work/GLMnet.f"
cat >> "$work/GLMnet.f" <<'EOF'

      double precision function dense_dot(n,a,b)
      integer n,i
      double precision a(n),b(n),acc
      acc=0.0d0
!$omp simd reduction(+:acc)
      do i=1,n
         acc=acc+a(i)*b(i)
      end do
      dense_dot=acc
      end
EOF

# Use double precision for default REAL and DOUBLE PRECISION. Keep the
# sequence numbers after column 72 in GLMnet.f out of the Fortran code.
flags=(-O2 -fPIC -fdefault-real-8 -fdefault-double-8 -ffp-contract=off)
mexflags=(-DMATLAB_MEX_FILE -D__LP64__ -I"$matlab/extern/include" -ffixed-line-length-none)
"$fc" "${flags[@]}" -std=legacy -ffixed-line-length-72 -fopenmp-simd \
    -c "$work/GLMnet.f" -o "$work/solver.o"
"$fc" "${flags[@]}" "${mexflags[@]}" -c "$work/glmnetMex.F" -o "$work/gateway.o"
"$fc" "${mexflags[@]}" -c "$matlab/extern/version/fortran_mexapi_version.F" -o "$work/version.o"

# Link the runtime archives so MATLAB does not depend on a Homebrew path.
name=glmnetMex.mexmaca64
xcrun clang -arch arm64 -dynamiclib -Wl,-dead_strip \
    -Wl,-exported_symbols_list,"$matlab/extern/lib/maca64/fortran_exportsmexfileversion.map" \
    -Wl,-install_name,@rpath/"$name" "$work/gateway.o" "$work/solver.o" "$work/version.o" \
    "$("$fc" -print-file-name=libgfortran.a)" "$("$fc" -print-file-name=libquadmath.a)" \
    "$("$fc" -print-file-name=libgcc.a)" -L"$matlab/bin/maca64" -lmx -lmex -o "$work/$name"
codesign --verify "$work/$name"
mv "$work/$name" "$name"
