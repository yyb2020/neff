"""Command-line entry point: neff {check, calibrate, estimate, markers, evaluate, correct, selftest}. `neff <atlas.h5ad>` without a subcommand runs `neff check`."""
import argparse, sys

from . import NAME, VERSION

SUBCOMMANDS = ('check', 'calibrate', 'estimate', 'markers', 'evaluate', 'correct', 'selftest')


def build_parser():
    ap = argparse.ArgumentParser(prog=NAME, description='Design-graph diagnostics for disease contrasts in integrated expression atlases.')
    ap.add_argument('--version', action='version', version=f'{NAME} {VERSION}')
    sub = ap.add_subparsers(dest='cmd')
    from . import check, calibrate, estimate, markers, evaluate, correct
    check.add_parser(sub); calibrate.add_parser(sub); estimate.add_parser(sub); markers.add_parser(sub); evaluate.add_parser(sub); correct.add_parser(sub)
    sub.add_parser('selftest', help='synthetic designs with known truth')
    return ap


def run(argv=None):
    """Parse the command line, run the subcommand and return its result (for use from Python)."""
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] not in SUBCOMMANDS and not argv[0].startswith('-'):
        argv = ['check'] + argv                         # no subcommand: run check
    ap = build_parser(); a = ap.parse_args(argv)
    if a.cmd == 'check':
        from .check import cmd_check; return cmd_check(a)
    if a.cmd == 'calibrate':
        from .calibrate import cmd_calibrate; return cmd_calibrate(a)
    if a.cmd == 'estimate':
        from .estimate import cmd_estimate; return cmd_estimate(a)
    if a.cmd == 'markers':
        from .markers import cmd_markers; return cmd_markers(a)
    if a.cmd == 'evaluate':
        from .evaluate import cmd_evaluate; return cmd_evaluate(a)
    if a.cmd == 'correct':
        from .correct import cmd_correct; return cmd_correct(a)
    if a.cmd == 'selftest':
        from .selftest import selftest; sys.exit(0 if selftest() else 1)
    ap.print_help()


def main(argv=None):
    """Console entry point: run the subcommand and exit with status 0 (the result is printed, not returned)."""
    run(argv)
    return 0


if __name__ == '__main__':
    main()
