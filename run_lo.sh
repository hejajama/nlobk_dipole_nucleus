#!/bin/bash
# LO rcBK (Balitsky running coupling) evolution of the dipole-proton and dipole-nucleus
# amplitudes with rcbk (~/code/rcbk) for the lo_mve and lo_mv1 fits.
# Initial conditions for nuclei are generated with generate_ic.py --fit lo_mve|lo_mv1.
# rcbk has Nf=3 hardcoded (no -nf flag) and freezes alpha_s at 0.7.
#
# Usage: ./run_lo.sh [njobs]   (prints commands with DRYRUN=1)

RCBK=${RCBK:-$HOME/code/rcbk/build/bin/rcbk}
NJOBS=${1:-7}
cd "$(dirname "$0")"

# fit: dir Qs0^2 gamma x0 e_c C^2
FITS=(
  "lo_mve 0.060 1 0.01 38.9 4.60"   # arXiv:2311.10491 Table 1, gamma=1 (MAP)
  "lo_mv1 0.104 1 0.01 1    14.5"   # arXiv:1309.6963 Table 1, MV
  "lo_mve_cc_set_0 0.05442448717799685 1 0.01 58.53206606227086 5.198474773289203"  # 2311.10491 posterior sample 0
)
COMMON="-rc BALITSKY -maxy 10 -fast"

cmds=()
for f in "${FITS[@]}"; do
  read -r dir qs gamma x0 ec c2 <<< "$f"
  if [ ! -s "$dir/proton.dat" ]; then
    cmds+=("$RCBK -ic MV $qs $gamma $x0 $ec -alphas_scaling $c2 $COMMON -minr 1e-6 -output $dir/proton.dat > $dir/proton.log 2>/dev/null")
  fi
  for ic in "$dir"/*/ic_*_b_*.dat; do
    out="$(dirname "$ic")/$(basename "$ic" | sed 's/^ic_//')"
    [ -s "$out" ] && continue
    # -minr after -ic FILE, which otherwise sets minr to the smallest r in the file
    cmds+=("$RCBK -ic FILE $ic $x0 -alphas_scaling $c2 $COMMON -minr 1e-6 -output $out > ${out%.dat}.log 2>/dev/null")
  done
done

if [ -n "$DRYRUN" ]; then printf '%s\n' "${cmds[@]}"; exit 0; fi
echo "Running ${#cmds[@]} jobs, $NJOBS in parallel"
printf '%s\n' "${cmds[@]}" | OMP_NUM_THREADS=1 xargs -P "$NJOBS" -I{} sh -c '{}'
echo "All done"
