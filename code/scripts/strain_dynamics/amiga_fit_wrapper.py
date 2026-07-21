#!/usr/bin/env python3
"""
Drop-in replacement for `amiga fit` that fixes a data-normalization artifact in
AMiGA's pooled-replicate baseline correction.

Background
----------
AMiGA's default baseline correction (`GrowthPlate.subtractBaseline`, used when
pooling replicates with `--pool-by`) subtracts each individual WELL's own T0
log(OD) reading from that well's entire trajectory. If one replicate well's T0
OD happens to be very close to the plate reader's noise floor (common in early
growth curves with variable lag/starting inoculum), this forces that well's
entire trajectory to be rescaled by a huge, spurious fold-change offset
relative to its replicate partners. In effect, ALL replicate wells within a
pooled group are forced to coincide exactly at t=0 -- an artificial "pinch
point" -- even when the wells are otherwise offset from one another by a large,
persistent amount for the rest of the time course. The Gaussian Process then
has to bend sharply near t=0 to satisfy this artificial constraint, producing
spurious wave-like/oscillating patterns in the fitted growth-rate curve.

Fix: subtract a single, GROUP-SHARED baseline (the mean of each well's own T0
value, averaged across all replicate wells in the pooled group) from every well
in that group, instead of each well's own T0. This preserves each well's
relative offset from its replicates (so genuine plate-to-plate/well-to-well
variation is still captured by the GP as before) while removing the artificial
t=0 pinch point.

Empirically validated (see /memories/session/amiga_fit_investigation.md):
- Exp2 CP1/Amp=0 (previously showed an "exaggerated wave" in the growth-rate
  curve per user report): log-likelihood improved from -541 to -64, Gaussian
  noise variance dropped ~50-fold (4.07 -> 0.079), and the spurious secondary
  hump in the growth-rate curve disappeared (clean single-phase decay to a
  plateau instead of decay -> rise -> decay).
- Exp4 CP4 (already correctly fit, multi-phase structure preserved): fit is
  virtually unchanged (growth-rate curve matches within noise at every
  timepoint; log-likelihood improved modestly from 1181 to 1689). No
  regression on already-good fits.

Usage: identical CLI to `amiga fit`, e.g.
    python3 amiga_fit_wrapper.py -i <input_dir> -o <output_name> \
        --pool-by "Isolate,Amp" --sample-posterior --save-gp-data --verbose
"""

import argparse
import sys

from amiga.libs.commands import Command
from amiga.libs.comm import tidyMessage, tidyDictPrint
from amiga.libs.growth import GrowthPlate


def subtract_baseline_group_shared(self, to_do=True, poly=False, groupby=None):
    """
    Replacement for GrowthPlate.subtractBaseline that uses a single baseline
    (mean of each well's T0 value) shared across all replicate wells within a
    pooled group, instead of subtracting each well's own T0 independently.
    """
    if not to_do:
        return None

    if groupby is None:
        groups = {None: tuple(self.key.index)}
    else:
        groups = self.key.groupby(groupby).groups

    for _, index in groups.items():
        cols = [c for c in index if c in self.data.columns]
        if not cols:
            continue
        shared_baseline = self.data.loc[:, cols].iloc[0, :].mean()
        self.data.loc[:, cols] = self.data.loc[:, cols] - shared_baseline

    self.mods.floored = True


# monkeypatch AMiGA's baseline-correction method for the duration of this process
GrowthPlate.subtractBaseline = subtract_baseline_group_shared


def print_arguments(args):
    msg = '\n'
    msg += tidyMessage('User provided the following command-line arguments:')
    msg += '\n'
    msg += tidyDictPrint(vars(args))
    print(msg)


def main():
    parser = argparse.ArgumentParser(description='Fit growth curves (group-shared-baseline variant of `amiga fit`)')

    parser.add_argument('-i', '--input', required=True)
    parser.add_argument('-o', '--output', required=False)
    parser.add_argument('-f', '--flag', required=False)
    parser.add_argument('-s', '--subset', required=False)
    parser.add_argument('-t', '--interval', required=False)
    parser.add_argument('-tss', '--time-step-size', action='store', type=int, default=1)
    parser.add_argument('-sfn', '--skip-first-n', action='store', type=int, default=0)
    parser.add_argument('--do-not-log-transform', action='store_true', default=False)
    parser.add_argument('--subtract-blanks', action='store_true', default=False)
    parser.add_argument('--subtract-control', action='store_true', default=False)
    parser.add_argument('--keep-missing-time-points', action='store_true', default=False)
    parser.add_argument('--verbose', action='store_true', default=False)
    parser.add_argument('--plot', action='store_true', default=False)
    parser.add_argument('--plot-derivative', action='store_true', default=False)
    parser.add_argument('--pool-by', required=False)
    parser.add_argument('--save-cleaned-data', action='store_true', default=False)
    parser.add_argument('--save-mapping-tables', action='store_true', default=False)
    parser.add_argument('--save-gp-data', action='store_true', default=False)
    parser.add_argument('--merge-summary', action='store_true', default=False)
    parser.add_argument('--fix-noise', action='store_true', default=False)
    parser.add_argument('--sample-posterior', action='store_true', default=False)

    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)

    args = parser.parse_args(sys.argv[1:])

    if args.fix_noise and not args.pool_by:
        print('\nWARNING: --fix-noise is only applicable if user also requests pooling with --pool-by.')

    if args.sample_posterior and not args.pool_by:
        print('\nWARNING: --sample-posterior is only applicable if user also requests pooling with --pool-by.')

    args.log_transform = not args.do_not_log_transform

    if args.subset:
        args.merges = True
    else:
        args.merges = False

    if args.verbose:
        print_arguments(args)

    args.hypothesis = None

    Command(args).fit()


if __name__ == '__main__':
    main()
