"""BAMBOO: bridging that allows for three kinds of differences between two datasets.

Written from the description in the article only:
Smits et al. 2025, Scientific Reports, https://doi.org/10.1038/s41598-024-84320-4

  1. Bridge samples whose total difference is far from the others are left out, and values
     below the limit of detection too. A protein that would keep fewer than 6 bridge samples
     keeps its low values and is flagged.
  2. One line through all bridge values of all proteins describes what is the same for the
     whole dataset: reference = intercept + slope * other. It is fitted with a robust regression.
  3. The median distance of the bridge samples from this line is the factor of each protein.
  4. new value = intercept + slope * value + factor of the protein.

The article does not name the kind of robust regression. Here it is the one of Huber.
"""

import numpy as np

MIN_SAMPLES = 10  # bridge samples, the article advises 10 to 12
MIN_VALUES = 6  # bridge samples of a protein above the limit of detection


def robust_line(x, y, tuning=1.345, steps=50):
    """Intercept and slope of a regression with the weights of Huber."""
    known = np.isfinite(x) & np.isfinite(y)
    x, y = x[known], y[known]
    weight = np.ones(len(x))
    line = np.array([0.0, 1.0])
    for _ in range(steps):
        before = line
        middle_x, middle_y = np.average(x, weights=weight), np.average(y, weights=weight)
        spread = np.sum(weight * (x - middle_x) ** 2)
        slope = np.sum(weight * (x - middle_x) * (y - middle_y)) / spread if spread > 0 else 1.0
        line = np.array([middle_y - slope * middle_x, slope])
        rest = y - line[0] - line[1] * x
        scale = np.median(np.abs(rest)) / 0.6745
        if scale == 0 or np.abs(line - before).max() < 1e-8:
            break
        weight = np.minimum(1, tuning * scale / np.maximum(np.abs(rest), 1e-12))
    return line


def unusual_samples(difference):
    """Bridge samples whose mean difference is more than 1.5 interquartile ranges outside the quartiles."""
    # The article adds up the differences. The mean gives the same order, and a missing value does not count as 0
    total = np.nanmean(difference, axis=0)
    low, high = np.nanquantile(total, [0.25, 0.75])
    return (total < low - 1.5 * (high - low)) | (total > high + 1.5 * (high - low))


def fit(reference, other, below):
    """Factors for the values of the other dataset.

    reference, other: one row per protein, one column per bridge sample. below: true if one of both is below the
    limit of detection. Returns the intercept, the slope, the factor of each protein, the flagged proteins and the
    samples that were left out.
    """
    out = unusual_samples(reference - other)
    first, second = np.where(out, np.nan, reference), np.where(out, np.nan, other)
    enough = (np.isfinite(first - second) & ~below).sum(axis=1) >= MIN_VALUES
    first = np.where(below & enough[:, None], np.nan, first)
    intercept, slope = robust_line(second.ravel(), first.ravel())
    return intercept, slope, np.nanmedian(first - (intercept + slope * second), axis=1), ~enough, out
