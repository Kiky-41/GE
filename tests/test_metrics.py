"""Small dependency-free self-check for forecasting metrics."""
from math import isclose, sqrt


def metrics(actual, forecast):
    if len(actual) != len(forecast) or not actual or any(x == 0 for x in actual):
        raise ValueError("actual and forecast must have equal nonzero length")
    errors = [a - f for a, f in zip(actual, forecast)]
    mae = sum(map(abs, errors)) / len(errors)
    rmse = sqrt(sum(e * e for e in errors) / len(errors))
    mape = 100 * sum(abs(e / a) for e, a in zip(errors, actual)) / len(errors)
    smape = 100 * sum(2 * abs(e) / (abs(a) + abs(f)) for e, a, f in zip(errors, actual, forecast)) / len(errors)
    return mae, rmse, mape, smape


if __name__ == "__main__":
    got = metrics([100, 200], [90, 220])
    expected = (15.0, sqrt(250), 10.0, 10.025062656641603)
    assert all(isclose(a, b, rel_tol=1e-12) for a, b in zip(got, expected)), (got, expected)
    print("metric self-check passed")
