import pytest
import math
from project import (
    Matrix,
    DimensionMismatchError,
    SingularMatrixError,
    InvalidMatrixError,
    determinant,
    invert_matrix,
    transpose,
    power_iteration,
    pagerank
)


# -------------------------
# Matrix initialisation
# -------------------------

def test_matrix_creation():
    A = Matrix([[1, 2], [3, 4]])
    assert A.data == [[1.0, 2.0], [3.0, 4.0]]
    assert A.rows == 2
    assert A.cols == 2


def test_empty_matrix():
    with pytest.raises(InvalidMatrixError):
        Matrix([])


def test_empty_row():
    with pytest.raises(InvalidMatrixError):
        Matrix([[]])


def test_inconsistent_rows():
    with pytest.raises(InvalidMatrixError):
        Matrix([[1, 2], [3]])


def test_non_numeric_elements():
    with pytest.raises(InvalidMatrixError):
        Matrix([[1, "hello"]])


# -------------------------
# Matrix arithmetic
# -------------------------

def test_addition():
    A = Matrix([[1, 2], [3, 4]])
    B = Matrix([[5, 6], [7, 8]])
    assert A + B == Matrix([[6, 8], [10, 12]])


def test_subtraction():
    A = Matrix([[5, 6], [7, 8]])
    B = Matrix([[1, 2], [3, 4]])
    assert A - B == Matrix([[4, 4], [4, 4]])


def test_addition_dimension_mismatch():
    A = Matrix([[1, 2]])
    B = Matrix([[1], [2]])
    with pytest.raises(DimensionMismatchError):
        A + B


def test_subtraction_dimension_mismatch():
    A = Matrix([[1, 2]])
    B = Matrix([[1], [2]])
    with pytest.raises(DimensionMismatchError):
        A - B


def test_scalar_multiplication():
    A = Matrix([[1, 2], [3, 4]])
    assert A * 2 == Matrix([[2, 4], [6, 8]])


def test_reverse_scalar_multiplication():
    A = Matrix([[1, 2], [3, 4]])
    assert 2 * A == Matrix([[2, 4], [6, 8]])


def test_scalar_division():
    A = Matrix([[2, 4], [6, 8]])
    assert A / 2 == Matrix([[1, 2], [3, 4]])


def test_matrix_multiplication():
    A = Matrix([[1, 2], [3, 4]])
    B = Matrix([[5, 6], [7, 8]])
    assert A @ B == Matrix([[19, 22], [43, 50]])


def test_matrix_multiplication_dimension_mismatch():
    A = Matrix([[1, 2]])
    B = Matrix([[1, 2]])
    with pytest.raises(DimensionMismatchError):
        A @ B


def test_negation():
    A = Matrix([[1, -2], [3, -4]])
    assert -A == Matrix([[-1, 2], [-3, 4]])


# -------------------------
# Identity and equality
# -------------------------

def test_identity_matrix():
    assert Matrix.identity(3) == Matrix([
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1]
    ])


def test_is_square():
    assert Matrix([[1, 2], [3, 4]]).is_square()
    assert not Matrix([[1, 2, 3], [4, 5, 6]]).is_square()


def test_matrix_equality():
    assert Matrix([[1, 2]]) == Matrix([[1, 2]])


def test_matrix_inequality():
    assert Matrix([[1, 2]]) != Matrix([[1, 3]])


def test_approximate_equality():
    assert Matrix([[1.0]]) == Matrix([[1.0 + 1e-10]])


# -------------------------
# Determinant
# -------------------------

def test_determinant_2x2():
    A = Matrix([[1, 2], [3, 4]])
    assert determinant(A) == pytest.approx(-2)


def test_determinant_3x3():
    A = Matrix([[1, 2, 3], [0, 1, 4], [5, 6, 0]])
    assert determinant(A) == pytest.approx(1)


def test_determinant_identity():
    assert determinant(Matrix.identity(3)) == pytest.approx(1)


def test_determinant_row_swap():
    A = Matrix([[0, 1], [1, 0]])
    assert determinant(A) == pytest.approx(-1)


def test_determinant_singular():
    A = Matrix([[1, 2], [2, 4]])
    assert determinant(A) == pytest.approx(0)


def test_determinant_non_square():
    with pytest.raises(DimensionMismatchError):
        determinant(Matrix([[1, 2, 3], [4, 5, 6]]))


# -------------------------
# Matrix inverse
# -------------------------

def test_inverse_2x2():
    A = Matrix([[4, 7], [2, 6]])
    expected = Matrix([[0.6, -0.7], [-0.2, 0.4]])
    assert invert_matrix(A) == expected


def test_inverse_identity():
    A = Matrix.identity(3)
    assert invert_matrix(A) == A


def test_inverse_with_pivoting():
    A = Matrix([[0, 1], [1, 2]])
    inverse = invert_matrix(A)
    assert A @ inverse == Matrix.identity(2)


def test_inverse_singular():
    A = Matrix([[1, 2], [2, 4]])
    with pytest.raises(SingularMatrixError):
        invert_matrix(A)


def test_inverse_non_square():
    with pytest.raises(DimensionMismatchError):
        invert_matrix(Matrix([[1, 2, 3], [4, 5, 6]]))


# -------------------------
# Transpose
# -------------------------

def test_transpose():
    A = Matrix([[1, 2, 3], [4, 5, 6]])
    assert transpose(A) == Matrix([[1, 4], [2, 5], [3, 6]])


def test_transpose_square():
    A = Matrix([[1, 2], [3, 4]])
    assert transpose(transpose(A)) == A


# -------------------------
# Power iteration
# -------------------------

def test_power_iteration_eigenvalue():
    A = Matrix([[2, 0], [0, 3]])
    eigenvalue, eigenvector = power_iteration(A)
    assert eigenvalue == pytest.approx(3, abs=1e-6)


def test_power_iteration_eigenvector_shape():
    A = Matrix([[2, 0], [0, 3]])
    eigenvalue, eigenvector = power_iteration(A)
    assert eigenvector.rows == 2
    assert eigenvector.cols == 1


def test_power_iteration_residual():
    A = Matrix([[2, 0], [0, 3]])
    eigenvalue, v = power_iteration(A)

    residual = (A @ v) - (v * eigenvalue)
    norm = math.sqrt(sum(row[0] ** 2 for row in residual.data))

    assert norm < 1e-6


def test_power_iteration_zero_matrix():
    A = Matrix([[0, 0], [0, 0]])
    eigenvalue, eigenvector = power_iteration(A)
    assert eigenvalue == 0


def test_power_iteration_non_square():
    with pytest.raises(DimensionMismatchError):
        power_iteration(Matrix([[1, 2, 3], [4, 5, 6]]))


# -------------------------
# PageRank
# -------------------------

def test_pagerank_scores_sum_to_one():
    A = Matrix([[0, 1], [1, 0]])
    scores = pagerank(A)
    assert sum(scores) == pytest.approx(1.0)


def test_pagerank_scores_non_negative():
    A = Matrix([[0, 1], [1, 0]])
    scores = pagerank(A)
    assert all(score >= 0 for score in scores)


def test_pagerank_symmetric_network():
    A = Matrix([[0, 1], [1, 0]])
    scores = pagerank(A)
    assert scores == pytest.approx([0.5, 0.5])


def test_pagerank_dead_end():
    A = Matrix([[0, 0], [1, 0]])
    scores = pagerank(A)
    assert sum(scores) == pytest.approx(1.0)


def test_pagerank_single_page():
    A = Matrix([[0]])
    assert pagerank(A) == pytest.approx([1.0])


def test_pagerank_non_square():
    with pytest.raises(DimensionMismatchError):
        pagerank(Matrix([[1, 2, 3], [4, 5, 6]]))