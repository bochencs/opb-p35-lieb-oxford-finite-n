"""Construct radial trial measures. All optimization scores are non-rigorous."""

import argparse
import json
import os
from pathlib import Path

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np
from numba import njit, prange, set_num_threads
from scipy.optimize import linear_sum_assignment, minimize
from scipy.special import gammaincinv


@njit(cache=True)
def normalize(flat):
    for offset in range(0, flat.size, 3):
        length = np.sqrt(sum3(flat, flat, offset, offset))
        for axis in range(offset, offset + 3):
            flat[axis] /= length


@njit(inline='always')
def sum3(left, right, off, pos):
    return (left[off] * right[pos] + left[off + 1] * right[pos + 1]
            + left[off + 2] * right[pos + 2])


@njit(cache=True)
def angular_energy(radius, flat, gradient):
    gradient.fill(0.)
    value = 0.
    for first in range(len(radius)):
        off = 3 * first
        for second in range(first):
            pos = 3 * second
            product = radius[first] * radius[second]
            cosine = sum3(flat, flat, off, pos)
            squared = (radius[first] - radius[second]) ** 2 + 2 * product * (1 - cosine)
            inverse = 1. / np.sqrt(squared)
            value += inverse
            factor = product * inverse / squared
            for axis in range(3):
                gradient[off + axis] += factor * flat[pos + axis]
                gradient[pos + axis] += factor * flat[off + axis]
    for off in range(0, flat.size, 3):
        radial = sum3(gradient, flat, off, off)
        for axis in range(off, off + 3):
            gradient[axis] -= radial * flat[axis]
    return value


@njit(cache=True)
def relax(radius, flat, steps):
    """Limited-memory quasi-Newton steps retracted to the product of spheres."""
    normalize(flat)
    gradient = np.empty_like(flat)
    trial_grad = np.empty_like(flat)
    trial = np.empty_like(flat)
    value = angular_energy(radius, flat, gradient)
    memory = 10
    displacement = np.empty((memory, flat.size))
    change = np.empty_like(displacement)
    inverse = np.empty(memory)
    alpha = np.empty(memory)
    scale = 1. / max(1., len(radius) / 4.)
    count = 0
    for step in range(steps):
        if gradient @ gradient < 1e-19 * len(radius):
            break
        descent = -gradient
        for index in range(count - 1, max(-1, count - memory - 1), -1):
            slot = index % memory
            alpha[slot] = inverse[slot] * (displacement[slot] @ descent)
            descent -= alpha[slot] * change[slot]
        descent *= scale
        for index in range(max(0, count - memory), count):
            slot = index % memory
            beta = inverse[slot] * (change[slot] @ descent)
            descent += (alpha[slot] - beta) * displacement[slot]
        slope = descent @ gradient
        length = 1.
        for attempt in range(22):
            trial[:] = flat + length * descent
            normalize(trial)
            next_value = angular_energy(radius, trial, trial_grad)
            if next_value <= value + .0001 * length * slope:
                break
            length *= .5
        if next_value >= value:
            break
        delta = trial - flat
        diff = trial_grad - gradient
        curvature = delta @ diff
        if curvature > 1.e-23:
            slot = count % memory
            displacement[slot] = delta
            change[slot] = diff
            inverse[slot] = 1. / curvature
            scale = curvature / (diff @ diff)
            count += 1
        flat[:] = trial
        gradient[:] = trial_grad
        value = next_value
    return value


@njit(parallel=True, cache=True)
def relax_batch(radius, directions, steps):
    values = np.empty(len(radius))
    for row in prange(len(radius)):
        values[row] = relax(radius[row], directions[row].reshape(-1), steps)
    return values


def initial_bins(number, pieces):
    signs = {3: '+--', 4: '+--+'}.get(number, '+-' * (number // 2))
    offsets = np.arange(pieces)
    return np.column_stack([column * pieces + (offsets if sign == '+' else offsets[::-1])
                            for column, sign in enumerate(signs)])


def initial_angles(number, pieces, starts, seed=463):
    """Retain the best local minimum independently at each anchor, then cross-seed."""
    bins = initial_bins(number, pieces)
    radii = gammaincinv(3.5, (bins + .5) / bins.size)
    random = np.random.default_rng(seed)
    best = np.full(pieces, np.inf)
    angles = np.empty((pieces, number, 3))
    for begin in range(0, starts, 32):
        trials = min(32, starts - begin)
        candidates = random.normal(size=(trials * pieces, number, 3))
        values = relax_batch(np.tile(radii, (trials, 1)), candidates, 450).reshape(trials, pieces)
        indices = values.argmin(axis=0)
        use = values.min(axis=0) < best
        best[use] = values.min(axis=0)[use]
        angles[use] = candidates[(indices * pieces + np.arange(pieces))[use]]
        if number == 60 and (begin // 32) % 4 == 0:
            print('random starts', begin + trials, 'mean energy', best.mean(), flush=True)
    if number > 2:
        for shift in (pieces // 2, pieces // 4, pieces // 8, 2, 1, 1):
            for sign in (-1, 1):
                trial = np.roll(angles, sign * shift, axis=0)
                values = relax_batch(radii, trial, 260)
                use = values < best
                angles[use], best[use] = trial[use], values[use]
    return angles


@njit(cache=True)
def assignment_cost(radius, cosine, active):
    pieces, number = radius.shape
    cost = np.zeros((pieces, pieces))
    for row in range(pieces):
        for other in range(number):
            if other == active[row]:
                continue
            fixed = radius[row, other]
            projection = 2 * fixed * cosine[row, active[row], other]
            for column in range(pieces):
                moving = radius[column, active[column]]
                squared = fixed * fixed + moving * (moving - projection)
                cost[row, column] += 1. / np.sqrt(squared)
    return cost


def reassign(bins, directions, radii, random, exchanges):
    """One active position per row. Even mixed-shell assignments preserve the tiling."""
    pieces, number = bins.shape
    rows = np.arange(pieces)
    radius = radii[bins]
    cosine = directions @ directions.transpose(0, 2, 1)
    changed = 0
    for shell in random.permutation(number - int(exchanges)):
        active = np.full(pieces, shell)
        if exchanges:
            active += random.integers(2, size=pieces)
        cost = assignment_cost(radius, cosine, active)
        cost -= np.diag(cost)[None, :].copy()
        columns = linear_sum_assignment(cost)[1]
        changed += np.count_nonzero(columns != rows)
        bins[rows, active] = bins[columns, active[columns]]
        radius[rows, active] = radius[columns, active[columns]]
    if exchanges:
        order = np.argsort(bins, axis=1)
        bins[:] = bins[rows[:, None], order]
        directions[:] = directions[rows[:, None], order]
    return changed


@njit(cache=True)
def orient(bins, directions, endpoint):
    """Coordinate descent for signs using the mixed second radial derivative."""
    pieces, number = bins.shape
    speeds = np.empty_like(bins)
    for row in range(pieces):
        radii = .5 * (endpoint[bins[row]] + endpoint[bins[row] + 1])
        delta = endpoint[bins[row] + 1] - endpoint[bins[row]]
        weights = np.zeros((number, number))
        for first in range(number):
            for second in range(first):
                left, right = radii[first], radii[second]
                cosine = directions[row, first] @ directions[row, second]
                squared = left**2 + right**2 - 2 * cosine * left * right
                mixed = (cosine * squared + 3 * (left - cosine * right) * (right - cosine * left))
                value = mixed * delta[first] * delta[second] / squared**2.5
                weights[first, second] = weights[second, first] = value
        best = np.inf
        for seed in range(4):
            signs = np.ones(number)
            for index in range(number):
                if (index // (seed + 1)) % 2:
                    signs[index] = -1
            for sweep in range(20):
                stable = True
                for index in range(number):
                    if signs[index] * (weights[index] @ signs) > 0.:
                        signs[index] *= -1
                        stable = False
                if stable:
                    break
            score = signs @ (weights @ signs)
            if score < best:
                speeds[row] = signs
                best = score
    return speeds


@njit(cache=True)
def indirect(radii, cumulants, cosine, weights):
    """Common-node quadrature of D - E and derivatives with respect to node radii."""
    value = 0.
    gradient = np.empty_like(radii)
    for node in range(len(weights)):
        for row in range(radii.shape[1]):
            local = 0.
            for first in range(radii.shape[2]):
                left = radii[node, row, first]
                ratio = cumulants[node, row, first] / left
                local += ratio
                derivative = -ratio / left
                for second in range(first):
                    right = radii[node, row, second]
                    dot = cosine[row, first, second]
                    squared = left**2 + right**2 - 2 * dot * left * right
                    inverse = 1. / np.sqrt(squared)
                    local -= inverse
                    derivative += (left - dot * right) * inverse / squared
                    gradient[node, row, second] += weights[node] * (right - dot * left) * inverse / squared
                gradient[node, row, first] = weights[node] * derivative
            value += weights[node] * local
    return value, gradient


def density_norm(radius, mass):
    """Stable cube-root difference quotient and derivative (the origin stays fixed)."""
    root = np.cbrt(radius)
    left, right = root[:-1], root[1:]
    width = np.diff(radius)
    denominator = left**2 + left * right + right**2
    terms = 3 * mass * np.cbrt(mass / (4 * np.pi * width)) / denominator
    change = terms / (3 * width)
    derivative = np.zeros_like(radius)
    derivative[1:] = -change - terms * (2 * right + left) / (3 * right**2 * denominator)
    derivative[1:-1] += (change[1:] - terms[1:] * (2 * left[1:] + right[1:])
                         / (3 * left[1:]**2 * denominator[1:]))
    return terms.sum(), derivative


class Quantile:
    def __init__(self, number, pieces, segments, degree):
        self.scale = 3 * 2**38
        angles = np.linspace(0., np.pi, segments + 1)
        self.knots = np.rint(number * self.scale * np.sin(angles / 2)**2).astype(np.int64)
        self.grid = self.knots / self.scale
        self.mass = np.diff(self.grid)
        self.base = np.diff(gammaincinv(3.5, np.minimum(self.grid / number, 1 - 1e-10)))
        self.basis = np.cos((angles[1:] - np.pi / (2 * segments))[:, None] * np.arange(1, degree + 1))
        self.params = np.zeros(degree)

    def radius(self, params=None):
        if params is None:
            params = self.params
        width = self.base * np.exp(self.basis @ params)
        return np.r_[0., np.cumsum(width)]

    def sample(self, bins):
        return np.interp((np.arange(bins.size) + .5) / len(bins), self.grid, self.radius())

    def speeds(self, bins, directions):
        endpoints = np.interp(np.arange(bins.size + 1) / len(bins), self.grid, self.radius())
        return orient(bins, directions, endpoints)

    def fit(self, bins, directions, iterations, order):
        nodes, weights = np.polynomial.legendre.leggauss(order)
        signs = self.speeds(bins, directions)
        cumulants = (bins + .5 + .5 * nodes[:, None, None] * signs) / len(bins)
        weights /= 2 * len(bins)
        lower = np.searchsorted(self.grid, cumulants) - 1
        frac = (cumulants - self.grid[lower]) / self.mass[lower]
        cosine = directions @ directions.transpose(0, 2, 1)

        def objective(params):
            radius = self.radius(params)
            interp = radius[lower] * (1 - frac) + radius[lower + 1] * frac
            value, grad = indirect(interp, cumulants, cosine, weights)
            norm, dnorm = density_norm(radius, self.mass)
            ratio = value / norm
            dvalue = np.bincount(lower.ravel(), (grad * (1 - frac)).ravel(), minlength=len(radius))
            dvalue += np.bincount(lower.ravel() + 1, (grad * frac).ravel(), minlength=len(radius))
            dratio = (dvalue - ratio * dnorm) / norm
            dlog = np.diff(radius) * np.cumsum(dratio[:0:-1])[::-1]
            return -ratio, -(dlog @ self.basis)

        if not iterations:
            return -objective(self.params)[0]
        result = minimize(objective, self.params, jac=True, method='L-BFGS-B',
                          bounds=[(-.55, .55)] * len(self.params),
                          options={'maxiter': iterations, 'ftol': 1.e-14, 'gtol': 1.e-10, 'maxcor': 20})
        self.params = result.x
        return -result.fun


def serialize(profile, bins, directions, output):
    pieces, number = bins.shape
    speeds = profile.speeds(bins, directions)
    unit = profile.scale // pieces
    assert unit * pieces == profile.scale
    starts = (bins + (speeds < 0)) * unit
    assert np.array_equal(np.sort(bins.ravel()), np.arange(bins.size))
    assert np.all(np.diff(profile.radius()) > 0.)
    data = dict(N=number, Q=profile.scale, T=profile.knots.tolist(), R=profile.radius().tolist(),
                U=(np.arange(pieces + 1) * unit).tolist(), start=starts.tolist(),
                speed=speeds.tolist(), dirs=directions.tolist())
    output.mkdir(parents=True, exist_ok=True)
    (output / f'N{number}.json').write_text(json.dumps(data, separators=(',', ':'), allow_nan=False) + '\n')


def subdivide(bins, directions, profile, factor):
    speeds = profile.speeds(bins, directions)
    sub = np.arange(factor)[None, :, None]
    fine = factor * bins[:, None, :] + np.where(speeds[:, None, :] > 0, sub, factor - 1 - sub)
    return fine.reshape(-1, bins.shape[1]), directions.repeat(factor, axis=0)


def construct(number, pieces, output, quick=False):
    random = np.random.default_rng(463)
    large = number == 60
    initial = 64 if large else pieces
    bins = initial_bins(number, initial)
    if large:
        seeds = initial_angles(number, 16, 4096)
        directions = seeds.repeat(initial // len(seeds), axis=0)
    elif number == 2:
        directions = np.tile([[[1., 0., 0.], [-1., 0., 0.]]], (pieces, 1, 1))
    else:
        directions = initial_angles(number, pieces, 96 if number == 10 else 3)
    profile = Quantile(number, pieces, 3456 if large else 6144, 36 if large else 72)
    order = 2 if large else 6
    relax_batch(profile.sample(bins)[bins], directions, 300)
    print(number, 'initial', profile.fit(bins, directions, 0, order), flush=True)
    stages = {2: 1, 3: 14, 4: 12, 10: 11, 60: 26} if quick else {2: 1, 3: 28, 4: 24, 10: 16, 60: 42}
    for stage in range(stages[number]):
        if large and stage in (17, stages[number] - 2):
            factor = 2 if stage == 17 else pieces // len(bins)
            bins, directions = subdivide(bins, directions, profile, factor)
        estimate = profile.fit(bins, directions, 65 if large else 200, order)
        radii = profile.sample(bins)
        relax_batch(radii[bins], directions, 180)
        if number > 2:
            for sweep in range(12 if large else 24):
                mixed = stage > 0 and sweep % 2 == 1
                changes = reassign(bins, directions, radii, random, mixed)
                if changes:
                    relax_batch(radii[bins], directions, 70)
                if not changes and (mixed or stage == 0):
                    break
        print(number, stage, len(bins), estimate, '->', profile.fit(bins, directions, 0, order), flush=True)
    bins, directions = subdivide(bins, directions, profile, 4)
    for step in range(3):
        relax_batch(profile.sample(bins)[bins], directions, 150)
        estimate = profile.fit(bins, directions, 24 if large else 140, order)
        print(number, 'fine', step, len(bins), estimate, flush=True)
    serialize(profile, bins, directions, output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--numbers', nargs='+', type=int, choices=(2, 3, 4, 10, 60), default=[2, 3, 4, 10, 60])
    parser.add_argument('--pieces', type=int, choices=(256, 384), default=384)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--output', type=Path, default=Path('submission'))
    parser.add_argument('--quick', action='store_true', help='use the shorter comparison schedule')
    args = parser.parse_args()
    set_num_threads(args.threads)
    for count in args.numbers:
        construct(count, args.pieces, args.output, args.quick)
