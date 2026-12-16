import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from aerolab import NACA4

EPS = np.finfo(np.float64).eps


def test_four_digit_parameters():
    assert NACA4("0012").designation == "0012"
    section = NACA4("5318")
    assert section.max_camber == 0.05
    assert section.camber_position == 0.3
    assert section.thickness_ratio == 0.18


def test_0012_is_symmetric_without_a_camber_singularity():
    section = NACA4("0012")
    with np.errstate(all="raise"):
        height, slope = section.mean_line([0, 0.25, 0.5, 1])
        points = section.coordinates(80)
    assert_array_equal(height, 0)
    assert_array_equal(slope, 0)
    upper, lower = points[40::-1], points[40:]
    assert_array_equal(upper[:, 0], lower[:, 0])
    assert_array_equal(upper[:, 1], -lower[:, 1])
    assert np.all(upper[1:-1, 1] > 0)


def test_2412_mean_line_in_metres_and_dimensionless_slope():
    section = NACA4("2412", chord=2.5)
    height, slope = section.mean_line([0, 0.25, 0.4, 0.75, 1])
    assert_allclose(height, [0, 11 / 256, 0.05, 19 / 576, 0], rtol=0, atol=4 * EPS)
    assert_allclose(slope, [0.1, 3 / 80, 0, -7 / 180, -1 / 15], rtol=0, atol=4 * EPS)


def test_thickness_approaches_the_trailing_edge_from_above():
    # The analytical derivative of h/c at x/c=1 for a 12% section is -0.14535.
    x = np.nextafter(1.0, 0.0)
    h = NACA4("0012").half_thickness(x)
    assert h > 0
    assert_allclose(h / (1 - x), 0.14535, rtol=0, atol=4 * EPS)


def test_interior_checkpoints_on_both_sides_of_maximum_camber():
    # Exact stations, rational mean-line normals and decimal arithmetic are
    # worked out in docs/geometry.md. N=12 puts x/c=1/4 and 3/4 at j=2 and 4.
    points = NACA4("2412").coordinates(12)
    assert_allclose(
        points[[4, 8, 2, 10]],
        [
            [0.2477737835085534, 0.0765532731052432],
            [0.2522262164914466, -0.0421782731052432],
            [0.7512125874929716, 0.0443752656922843],
            [0.7487874125070284, -0.0179863768033954],
        ],
        rtol=0,
        atol=8 * EPS,
    )
    symmetric = NACA4("0012").coordinates(12)
    assert_allclose(symmetric[3], [0.5, 0.0528615020005716], rtol=0, atol=8 * EPS)


@pytest.mark.parametrize("designation", ["0012", "2412"])
def test_edge_indices_and_closed_thickness(designation):
    section = NACA4(designation, chord=1.75)
    points = section.coordinates(160)
    assert_array_equal(section.half_thickness([0, 1]), [0, 0])
    assert_array_equal(points[[0, -1]], [[1.75, 0], [1.75, 0]])
    assert_array_equal(points[80], [0, 0])
    assert np.count_nonzero(np.all(points == [0, 0], axis=1)) == 1
    assert points[1, 1] > 0 > points[-2, 1]


@pytest.mark.parametrize(
    "designation", [12, None, "", "012", "00012", " 012", "24x2", "００１２"]
)
def test_invalid_designation_format(designation):
    with pytest.raises(ValueError, match="four ASCII digits"):
        NACA4(designation)


@pytest.mark.parametrize("designation", ["0000", "2400", "2012", "0412"])
def test_unsupported_sections(designation):
    with pytest.raises(ValueError, match="thickness|camber"):
        NACA4(designation)


@pytest.mark.parametrize("count", [-4, 0, 2, 5, 12.0, True, "80"])
def test_invalid_panel_count(count):
    with pytest.raises(ValueError, match="even integer"):
        NACA4("0012").coordinates(count)


@pytest.mark.parametrize(
    "chord", [0, -1, np.nan, np.inf, -np.inf, True, "1.0", 10**500]
)
def test_invalid_chord(chord):
    with pytest.raises(ValueError, match="chord"):
        NACA4("2412", chord=chord)


@pytest.mark.parametrize("x", [-0.01, 1.01, np.nan, np.inf, 0.5j])
def test_invalid_stations(x):
    section = NACA4("0012")
    with pytest.raises(ValueError, match="x_over_c"):
        section.mean_line(x)
    with pytest.raises(ValueError, match="x_over_c"):
        section.half_thickness(x)
