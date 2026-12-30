"""Prepare a MATLAB and CarSim case from a local vehicle export."""

import argparse
import json
import re
import shutil
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

HERE = Path(__file__).resolve().parent


def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))


def save(path, values):
    path.write_text(json.dumps(values, indent=2, ensure_ascii=True, allow_nan=False)+'\n', encoding='ascii')


def extract_vehicle(path):
    lines = Path(path).read_text('latin1').splitlines()

    def tables(key):
        for i, row in enumerate(lines):
            name = row.strip().split(' ', 1)[0].split('(')[0]
            if name != key:
                continue
            values = []
            for z in lines[i+1:]:
                z = z.split('!')[0].strip()
                if not z:
                    continue
                if z.startswith('ENDTABLE'):
                    break
                values.append([float(t.strip()) for t in z.split(',')])
            yield np.asarray(values)

    def common(key):
        values = list(tables(key))
        if len(values) != 4 or any(not np.array_equal(values[0], v) for v in values):
            raise ValueError(f'{key} requires four identical wheel tables.')
        return values[0]

    fy, mz = common('FY_TIRE_CARPET'), common('MZ_TIRE_CARPET')
    if not np.array_equal(fy[0], mz[0]) or not np.array_equal(fy[:, 0], mz[:, 0]):
        raise ValueError('FY/MZ grids must be identical')

    x = mz[1:, 0]*np.pi/180
    a = np.r_[-x[::-1], 0., x]
    z = np.r_[0., mz[0, 1:]]

    def extend(table):
        # Odd symmetry in slip angle, with a zero-load column.
        y = np.c_[np.zeros(len(x)), table[1:, 1:]]
        return np.r_[-y[::-1], np.zeros((1, len(z))), y]

    f = extend(fy)
    m = extend(mz)
    ca = CubicSpline(a, m, axis=0).c
    coeff = CubicSpline(z, ca, axis=2).c.transpose(3, 1, 2, 0)

    L, lf = 2.910, 1.049562958
    loads = 1501*9.80665*np.array([L-lf, lf])/(2*L)
    # Twice the single-tire slope at zero slip gives the axle stiffness.
    origin = 2*RectBivariateSpline(a, z, f, kx=3, ky=3, s=0).ev(np.zeros(2), loads, dx=1)
    grid = dict(alphaBreaks_rad=a.tolist(), loadBreaks_N=z.tolist())
    fm = dict(grid, forceValues_N=f.tolist())
    mm = dict(grid, momentValues_Nm=m.tolist(), coefficientShape=list(coeff.shape),
              coefficients=coeff.ravel(order='F').tolist(), originC_NperRad=origin.tolist())

    left, right = tables('RACK_KIN_TABLE')
    r = np.linspace(-45., 45., 1801)
    if not all(q[0, 0] <= r[0] and q[-1, 0] >= r[-1] for q in (left, right)):
        raise ValueError('Rack maps must cover -45 to 45 mm.')
    if not any(re.match(r'^RACK_TRAVEL_COEFFICIENT\s+44\.12\s*/\s*360', z.strip()) for z in lines):
        raise ValueError('Expected rack travel of 44.12 mm per turn.')
    front = sum(np.interp(r, t[:, 0], t[:, 1]) for t in (left, right))/2
    if not np.all(np.diff(front) > 0):
        raise ValueError('Non-monotone front steering map')
    steer = dict(frontDeg=front.tolist(), SWdeg=(r*360/44.12).tolist(), Cfactor_mm_per_revolution=44.12)
    return fm, mm, steer


def prepare(case, base, out):
    inputs = HERE/'controller'
    inventory = read(inputs/'cases.json')
    road, _, mode = case.rpartition('_')
    if road not in inventory or mode not in ('F', 'A'):
        raise ValueError(f'Unknown case: {case}')
    out = out.resolve()
    if out.is_relative_to(HERE):
        raise ValueError('Case directory must be outside the source tree.')

    scenario = inventory[road]
    params = read(inputs/'settings/mpc.json')
    rule = read(inputs/'settings/schedule.json') if mode == 'A' else {}
    params['previewWeight'] = dict(rule, enabled=(mode == 'A'))
    fm, mm, steering = extract_vehicle(base)

    out.mkdir(parents=True)
    shutil.copytree(inputs/'src', out/'src')
    for part in ('data', 'protocol', 'results', 'runtime/cache', 'runtime/temp', 'runtime/codegen'):
        (out/part).mkdir(parents=True)
    for p in (inputs/'model').glob('*.json'):
        shutil.copy2(p, out/'protocol'/p.name)

    config = out/'protocol/controller.json'
    save(config, params)
    save(out/'protocol/startup_fy.json', fm)
    save(out/'protocol/aligning_shape_prior.json', mm)
    ref = out/'data/ISO_DLC_reference.csv'
    shutil.copy2(inputs/'paths'/ref.name, ref)
    shutil.copy2(base, out/'data/base.par')
    scenario.update(name=case, controllerConfig=str(config), steerMap=steering,
                    coordinatorConfig=str(out/'protocol/live_coordinator.json'),
                    referenceFile=str(ref))
    save(out/'protocol'/(case+'.case.json'), scenario)

    launcher = """root = fileparts(mfilename('fullpath'));
cd(root)
src = fullfile(root, 'src');
addpath(src, '-begin');
target = fullfile(src, ['mpc_rollout.' mexext]);
if ~isfile(target)
    mex('-R2017b', '-outdir', src, fullfile(src, 'mpc_rollout.cpp'));
    rehash
end
assert(strcmpi(which('mpc_rollout'), target), 'Wrong prediction module on MATLAB path.');
mpc_run('%s');
"""
    (out/'run_case.m').write_text(launcher % case, encoding='ascii')
    return out/'run_case.m'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', nargs='?', help='Road key with _F (fixed) or _A (adaptive)')
    parser.add_argument('--list', action='store_true', help='List road keys')
    parser.add_argument('--base', type=Path, help='CarSim vehicle parameter export')
    parser.add_argument('--out', type=Path, help='New case directory')
    args = parser.parse_args()
    if args.list:
        print('\n'.join(read(HERE/'controller/cases.json')))
    else:
        if not (args.case and args.base and args.out):
            parser.error('Required arguments: case, --base, --out')
        print(prepare(args.case, args.base, args.out))
