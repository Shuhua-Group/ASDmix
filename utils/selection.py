import numpy as np
from scipy import stats


MIN_VALID_HAPLOTYPES = 2
FLOAT_EPSILON = np.finfo(float).eps
SMALLEST_POSITIVE_FLOAT = np.nextafter(0.0, 1.0)
TIE_RTOL = FLOAT_EPSILON
TIE_ATOL = SMALLEST_POSITIVE_FLOAT

UNRESOLVED_PREFIX = "Unresolved model:"
INSUFFICIENT_HAPLOTYPES = (
	"Unresolved model: insufficient valid haplotypes"
)
INDISTINGUISHABLE_TOPOLOGIES = (
	"Unresolved model: two or more candidate topologies are indistinguishable"
)
INCONSISTENT_TOPOLOGIES = (
	"Unresolved model: inconsistent three-population topologies"
)


def one_sample_t_or_nan(values):
	"""Return a one-sample t statistic, or NaN when it cannot be estimated."""
	values = np.asarray(values, dtype=float)
	valid_values = values[np.isfinite(values)]
	if len(valid_values) < MIN_VALID_HAPLOTYPES:
		return np.nan

	# Handle zero-variance samples explicitly: the limiting t statistic is
	# zero for an all-zero sample and signed infinity for a nonzero constant.
	if np.all(valid_values == valid_values[0]):
		return 0.0 if valid_values[0] == 0 else np.copysign(np.inf, valid_values[0])

	t_value = stats.ttest_1samp(valid_values, popmean=0).statistic
	return float(t_value) if not np.isnan(t_value) else np.nan


def select_unique_min_abs(values):
	"""Return (best index, error message) using float-limit tie handling."""
	values = np.asarray(values, dtype=float)

	# All candidates must be estimable for a comparable model selection.
	if values.size == 0 or np.any(np.isnan(values)):
		return None, INSUFFICIENT_HAPLOTYPES

	abs_values = np.abs(values)
	minimum = np.min(abs_values)
	tied = np.flatnonzero(
		np.isclose(abs_values, minimum, rtol=TIE_RTOL, atol=TIE_ATOL)
	)
	if len(tied) != 1:
		return None, INDISTINGUISHABLE_TOPOLOGIES

	return int(tied[0]), None


def is_unresolved(model):
	"""Return True when model contains a concise unresolved-model message."""
	return isinstance(model, str) and model.startswith(UNRESOLVED_PREFIX)
