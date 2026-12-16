"""Offline algebra, exponent checks and floating-point full-chain regression."""
import os

for variable in ('VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[variable] = '2'

from math import comb, factorial
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.linalg import eigh


def algebra():
    delta = sp.Symbol('delta', real=True)
    spin = sp.diag(1, -1)
    block = sp.Matrix([[delta, 1], [1, -delta]]) / 2
    square = 1 + delta**2
    fixed = 2 * delta * block / square
    residual = spin - fixed
    assert (block * fixed - fixed * block).applyfunc(sp.cancel).is_zero_matrix
    assert (block * residual + residual * block).applyfunc(sp.cancel).is_zero_matrix
    assert (residual**2 - sp.eye(2) / square).applyfunc(sp.cancel).is_zero_matrix
    assert sp.integrate(1 / square, (delta, -sp.oo, sp.oo)) == sp.pi
    width = sp.Symbol('W', positive=True)
    density = (2 * width - delta) / (4 * width**2)
    for scale in (sp.S.One, sp.Rational(1, 2)):
        kernel = scale / (scale**2 + delta**2)
        integral = sp.integrate(2 * density * kernel, (delta, 0, 2 * width))
        exact = (sp.atan(2 * width / scale) / width
                 - scale * sp.log(1 + 4 * width**2 / scale**2) / (4 * width**2))
        assert sp.simplify(integral - exact) == 0
        remainder = integral - sp.pi / (2 * width)
        assert sp.limit(width * remainder, width, sp.oo) == 0
        assert sp.limit(width**2 * remainder / sp.log(width), width, sp.oo) == -scale / 2
        print(f'  scale={scale}: {exact}; log(W)/W^2 coefficient={-scale / 2}')
    log_two, log_three = Fraction(14, 10), Fraction(22, 10)
    for base, bound in ((2, log_two), (3, log_three)):
        assert sum((bound / 2)**order / factorial(order) for order in range(10)) > base
    gap, radius, tiny = 360, 120, 80
    assert 2 * radius + tiny < gap
    rare = 1000 - gap - log_three
    discarded = min(2 * rare, 1000 + tiny - log_three)
    regular = 1000 + gap - 2 * log_two - log_three
    squared = rare + 2 * (min(gap, 2 * radius) - log_two)
    cross = (1000 + squared) / 2
    assert discarded > 1070 and squared > 1110 and cross > 1055
    assert min(regular, discarded, squared, cross, 1000 + gap - log_two) > 1040
    assert Fraction(radius, 4000000) > Fraction(1, 100000)
    print('symbolic identities and power margins PASS')


def check(length):
    states = np.array([word for word in range(1 << length) if word.bit_count() == length // 2])
    spins = 2 * ((states[:, None] >> np.arange(length)) & 1) - 1
    center = length // 2 - 1
    dimension = comb(length, length // 2)
    fields = np.random.default_rng(663 + length).uniform(-1e4, 1e4, length)
    fields[center + 1] = fields[center] + .37
    diagonal = spins @ (fields / 2) + (spins[:, :-1] * spins[:, 1:]).sum(axis=1) / 4
    matrix = np.diag(diagonal)
    prediction = np.zeros(2)
    for edge in range(length - 1):
        rows = np.flatnonzero(spins[:, edge] != spins[:, edge + 1])
        assert len(rows) == 2 * comb(length - 2, length // 2 - 1)
        cols = np.searchsorted(states, states[rows] ^ (3 << edge))
        matrix[rows, cols] = .5
        if center in (edge, edge + 1):
            shift = np.zeros(len(rows))
            if edge:
                shift += spins[rows, edge - 1] / 2
            if edge + 2 < length:
                shift -= spins[rows, edge + 2] / 2
            gap = fields[edge] - fields[edge + 1] + shift
            assert np.allclose(diagonal[rows] - diagonal[cols], spins[rows, edge] * gap)
            frequency = np.hypot(1, gap)
            prediction += [(np.sum((1 - np.sinc(3 * frequency / np.pi)) / frequency**2)) / dimension,
                           np.sum(frequency**-2) / dimension]
    assert np.array_equal(matrix, matrix.T)
    energies, vectors = eigh(matrix, driver='evd', overwrite_a=True)
    assert np.min(np.diff(energies)) > 1e-8
    weights = (vectors.T @ (spins[:, center, None] * vectors))**2 / dimension
    assert abs(weights.sum() - 1) < 1e-11
    loss = 0.
    moment = 0.
    for start in range(0, dimension, 128):
        chunk = slice(start, start + 128)
        gaps = energies[chunk, None] - energies
        loss += np.sum(weights[chunk] * (1 - np.sinc(3 * gaps / np.pi)))
        moment += np.sum(weights[chunk] * gaps**2)
    degree = 1 if length == 2 else 2
    assert abs(moment - degree * length / (2 * (length - 1))) < 1e-8
    actual = np.array([loss, 1 - weights.trace()])
    error = np.max(abs(actual - prediction))
    print(f'  L={length:2} dim={dimension:4} ED={actual[0]:.7f},{actual[1]:.7f} '
          f'dimer={prediction[0]:.7f},{prediction[1]:.7f} maxerr={error:.7f}')
    assert error < .01


def ensemble(width):
    generator = np.random.default_rng(663)
    words = np.array([3, 5, 6, 9, 10, 12])
    spins = 2 * ((words[:, None] >> np.arange(4)) & 1) - 1
    template = np.diag((spins[:, :-1] * spins[:, 1:]).sum(axis=1) / 4)
    for edge in range(3):
        rows = np.flatnonzero(spins[:, edge] != spins[:, edge + 1])
        template[rows, np.searchsorted(words, words[rows] ^ (3 << edge))] = .5
    batches = []
    count = 4000
    indices = np.arange(count)
    uniform = 1 / (2 * width)
    for batch in range(50):
        fields = generator.uniform(-width, width, (count, 4))
        centers = fields[:, ::2]
        lower = np.arctan(-width - centers)
        spans = np.arctan(width - centers) - lower
        choice = generator.integers(0, 3, count)
        angles = lower + generator.random((count, 2)) * spans
        candidates = np.column_stack((fields[:, 1], centers + np.tan(angles)))
        fields[:, 1] = candidates[indices, choice]
        densities = 1 / (spans * (1 + (fields[:, 1:2] - centers)**2))
        weights = 3 * uniform / (uniform + densities.sum(axis=1))
        matrices = np.broadcast_to(template, (count, 6, 6)).copy()
        matrices[:, np.arange(6), np.arange(6)] += fields @ spins.T / 2
        energies, vectors = np.linalg.eigh(matrices)
        assert np.min(np.diff(energies, axis=1)) > 1e-10
        magnetizations = vectors.transpose(0, 2, 1)**2 @ spins[:, :2]
        losses = 1 - np.mean(magnetizations**2, axis=1)
        batches.append(width * np.mean(weights[:, None] * losses, axis=0))
    means = np.mean(batches, axis=0)
    errors = np.std(batches, axis=0, ddof=1) / np.sqrt(len(batches))
    print(f'  W={width:3}  {means[0]:.4f} +/- {errors[0]:.4f}   '
          f'{means[1]:.4f} +/- {errors[1]:.4f}')
    assert np.all(errors < .02)
    return means, errors


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    print('1. Symbolic resonance identities, triangular integrals and exponent margins')
    algebra()
    print('2. Tuned dynamical replacement regression (not iid): W=10000, detuning=0.37')
    print(f'  T*={np.exp(1e-5 * np.log(10000)**2):.8f}; losses at (3, infinity), tolerance 0.01')
    for size in range(2, 15, 2):
        check(size)
    print('3. Importance-sampled iid L=4 ED: W times mean plateau loss +/- one batch SE')
    print('         boundary            interior   (limits pi/3, 2pi/3)')
    targets = np.pi * np.array([1, 2]) / 3
    for disorder in (50, 200, 800):
        estimate, uncertainty = ensemble(disorder)
        assert np.all(abs(estimate - targets) < 4 / disorder + 4 * uncertainty)
    assert np.all(abs(estimate - targets) < 3 * uncertainty)
    print('PASS: finite checks only; see PROOF.md for the uniform theorem.')
