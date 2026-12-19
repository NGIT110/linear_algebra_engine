import math

# Global constants
EPSILON = 1e-9

class DimensionMismatchError(Exception):
    '''Raised when matrices are incompatible'''
    pass

class SingularMatrixError(Exception):
    '''Raised when matrix has determinant 0'''
    pass

class InvalidMatrixError(Exception):
    '''Raised when matrix is not valid'''
    pass


class Matrix():
    '''Defines a matrix'''

    def __init__(self, data):

        if len(data) == 0: # Checks if matrix is empty
            raise InvalidMatrixError("Matrix cannot be empty")

        expected = len(data[0])

        if expected == 0: # Check if first row is empty
            raise InvalidMatrixError("Rows cannot be empty")

        if not all(len(row) == expected for row in data): # Checks if all rows are same length
            mismatched_indices = [i for i, sub in enumerate(data) if len(sub) != expected] #  Finds all rows where lengths do not match
            raise InvalidMatrixError(f"Matrix is missing an element at row(s): {mismatched_indices}")

        try:
            self.data = [[float(val) for val in row] for row in data] # Converts each element to float then then builds new list

        except (ValueError, TypeError):
            raise InvalidMatrixError("Elements in a matrix must be numbers")

        self.rows = len(self.data)
        self.cols = expected

    def __str__(self):

        max_width = max(len(f"{element:.4f}") for row in self.data for element in row) # Finds widest formatted string 

        string_rows = []
        for row in self.data:
            aligned_elements = [f"{element:.4f}".rjust(max_width) for element in row] # Right aligns every element with the mximum width
            string_rows.append(" ".join(aligned_elements)) # Joins elements with spaces

        return "\n".join(string_rows) # Joins rows with newlines

    def __add__(self, other):
        '''Adds 2 matrices'''

        if not isinstance(other, Matrix): # Checks if other is also matrix
            return NotImplemented # Signals operator doesn't support addition of non-matrices
        
        if self.rows != other.rows or self.cols != other.cols:
            raise DimensionMismatchError(f"Cannot add a {self.rows}x{self.cols} from a {other.rows}x{other.cols} matrix")

        new_matrix = Matrix([[a+b for a, b in zip(row_a, row_b)] for row_a, row_b in zip(self.data, other.data)])

        return new_matrix

    def __sub__(self, other):
        '''Subtracts 1 matrix from another'''

        if not isinstance(other, Matrix):
            return NotImplemented 
        
        if self.rows != other.rows or self.cols != other.cols:
            raise DimensionMismatchError(f"Cannot subtract a {other.rows}x{other.cols} from a {self.rows}x{self.cols} matrix")

        new_matrix = Matrix([[a-b for a, b in zip(row_a, row_b)] for row_a, row_b in zip(self.data, other.data)])

        return new_matrix

    def __mul__(self, other):
        '''Multiplies matrix by scalar'''

        if isinstance(other, float) or isinstance(other, int):
            return Matrix([[a*other for a in row_a] for row_a in self.data])
        else:
            return NotImplemented

    def __rmul__(self, other):
        '''Completes reverse multiplication if self is the scalar'''
        return self * other

    def __neg__(self):
        '''Returns negative matrix'''
        return self * -1

    def __truediv__(self, other):
        '''Completes true division'''

        if not isinstance(other, float) and not isinstance(other, int):
            return NotImplemented

        if other == 0:
            raise ZeroDivisionError("division by 0")

        return Matrix([[a / other for a in row_a] for row_a in self.data])

    def __matmul__(self, other):
        '''Multiplies 2 matrices'''

        if not isinstance(other, Matrix):
            return NotImplemented 

        if self.cols != other.rows:
            raise DimensionMismatchError(f"Cannot multiply a {self.rows}x{self.cols} matrix with a {other.rows}x{other.cols} matrix")

        result_data = [[0.0 for _ in range(other.cols)] for _ in range(self.rows)] # Initialises resulting matrix with correct size

        # Completes matrix multiplication with 3 loops - O(n^3)
        for i in range(self.rows):
            for j in range(other.cols):
                for k in range(self.cols):
                    result_data[i][j] += self.data[i][k] * other.data[k][j]

        return Matrix(result_data)

    @classmethod
    def identity(cls, n):
        '''Creates an identity Matrix'''

        identity_data = [[0 for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if i == j:
                    identity_data[i][j] = 1

        return cls(identity_data)

    def is_square(self):
        '''Checks if a matrix is a square'''
        return self.rows == self.cols

    def __eq__(self, other):
        '''Checks for equality'''
    
        if not isinstance(other, Matrix):
            return NotImplemented 

        if self.rows != other.rows or self.cols != other.cols: # Checks if 2 matrices are same shape
            return False

        # Compares each corresponding element
        for row_a, row_b in zip(self.data, other.data):

            if not all(math.isclose(a, b, abs_tol=EPSILON) for a, b in zip(row_a, row_b)): # Checks for approximate eqaulity
                return False

        return True

    def __repr__(self):
        '''Represents Matrix in string form for testing'''
        return f"Matrix({self.data})"


def determinant(matrix):
    '''Returns Determinant of a matrix'''

    if not isinstance(matrix, Matrix):
        raise InvalidMatrixError("Not a valid matrix, so cannot find determinant")

    if not matrix.is_square():
        raise DimensionMismatchError("Cannot find determinant of non-square matrix")

    matrix_copy = [row[:] for row in matrix.data]


    def _gaussian_elimination(data):
        '''Helper for determinant function'''

        n = len(data)
        sign = 1

        for i in range(n):
            # Find row with largest absolute value
            pivot_row = i
            for k in range(i+1, n):
                if abs(data[k][i]) > abs(data[pivot_row][i]):
                    pivot_row = k

            # if largest element in column is 0, matrix is singular
            if abs(data[pivot_row][i]) < 1e-12:
                return 0

            # Swaps rows
            if pivot_row != i:
                data[i], data[pivot_row] = data[pivot_row], data[i]
                sign *= -1 # Flips sign

            # Eliminates elements below pivot
            for k in range(i+1, n):
                factor = data[k][i] / data[i][i]
                for j in range(i, n):
                    data[k][j] -= factor * data[i][j]

        det = sign
        for i in range(n):
            det *= data[i][i]

        return det

    return _gaussian_elimination(matrix_copy)

def invert_matrix(matrix):
    '''Returns the inverse of a square Matrix'''

    # Validate the Matrix object before accessing .data
    if not isinstance(matrix, Matrix):
        raise InvalidMatrixError("Not a valid matrix, so cannot find inverse")

    if not matrix.is_square():
        raise DimensionMismatchError("Cannot find inverse of non-square matrix")

    A = matrix.data
    n = matrix.rows

    # Build the augmented matrix [A | I]
    M = []
    for i in range(n):
        identity_row = [1.0 if i == j else 0.0 for j in range(n)]
        M.append(A[i][:] + identity_row)

    # Process one column at a time
    for i in range(n):

        # Partial Pivoting: find the largest value in column i
        pivot_row = i
        for r in range(i + 1, n):
            if abs(M[r][i]) > abs(M[pivot_row][i]):
                pivot_row = r

        # Check if the matrix is singular 
        if abs(M[pivot_row][i]) < 1e-12:
            raise SingularMatrixError("Cannot find inverse if matrix has 0 determinant")

        # Swap the current row with the best pivot row
        if pivot_row != i:
            M[i], M[pivot_row] = M[pivot_row], M[i]

        # Scale the pivot row so the pivot becomes 1
        pivot_value = M[i][i]
        for c in range(2 * n):
            M[i][c] /= pivot_value

        # Eliminate all other entries in column i
        for r in range(n):
            if r != i:
                factor = M[r][i]
                for c in range(2 * n):
                    M[r][c] -= factor * M[i][c]

    # Extract the right half and return a new Matrix object
    inverse_data = [row[n:] for row in M]
    return Matrix(inverse_data)


def transpose(matrix):
    '''Transposes a matrix'''

    if not isinstance(matrix, Matrix):
        raise InvalidMatrixError("Not a valid matrix, so cannot transpose")

    A = matrix.data
    rows = matrix.rows
    cols = matrix.cols
    
    # Swap rows and columns
    transposed_data = []
    for j in range(cols):
        new_row = []
        for i in range(rows):
            new_row.append(A[i][j])
        transposed_data.append(new_row)
    
    # Return a new Matrix object
    return Matrix(transposed_data)
    
def power_iteration(matrix, max_iter=500, tol=EPSILON):
    '''Returns the largest eigenvalue and its respective eigenvector'''

    if not isinstance(matrix, Matrix):
        raise InvalidMatrixError("Not a valid matrix, so cannot do power iteration")

    if not matrix.is_square():
        raise DimensionMismatchError("Cannot perform power iteration on non-square matrix")

    n = matrix.rows

    # Start with a n x 1 column vector
    init_val = 1.0 / math.sqrt(n)
    v = Matrix([[init_val] for _ in range(n)])
    eigenvalue = 0.0

    for _ in range(max_iter):
        # Multiply w = A @ v
        w = matrix @ v

        # Calculate Euclidean norm ||w||
        norm = math.sqrt(sum(row[0] ** 2 for row in w.data))
        if norm < 1e-12:
            return 0.0, v

        # Normalize using Matrix.__truediv__
        v_next = w / norm

        # Rayleigh quotient: lambda = (v^T @ A @ v)[0][0]
        rayleigh_matrix = transpose(v_next) @ (matrix @ v_next)
        eigenvalue_next = rayleigh_matrix.data[0][0]

        # Calculate the residual: r = Av - lambda*v
        Av = matrix @ v_next
        lambda_v = v_next * eigenvalue_next
        residual = Av - lambda_v

        # Calculate the Euclidean norm of the residual
        residual_norm = math.sqrt(
            sum(row[0] ** 2 for row in residual.data)
        )

        # Check convergence using the residual norm
        if residual_norm < tol:
            return round(eigenvalue_next, 9), v_next

        v = v_next
        eigenvalue = eigenvalue_next

    return round(eigenvalue, 9), v

def pagerank(matrix, d=0.85, max_iter=500, tol=EPSILON,):
    '''Simple page rank algorithm'''

    if not isinstance(matrix, Matrix):
        raise InvalidMatrixError("Not a valid matrix, so cannot compute PageRank")
    if not matrix.is_square():
        raise DimensionMismatchError("Cannot compute PageRank on a non-square matrix")

    n = matrix.rows
    
    # Create an empty n x n grid filled with 0.0 for the Transition Matrix (M)
    M_data = []
    for row in range(n):
        new_row = []
        for col in range(n):
            new_row.append(0.0)
        M_data.append(new_row)
    
    # Fill M_data and fix Dead Ends
    for col in range(n):
        col_sum = 0.0
        for row in range(n):
            col_sum += matrix.data[row][col]
            
        # Calculate the link probabilities for this column
        for row in range(n):
            if col_sum == 0:
                M_data[row][col] = 1.0 / n
            else:
                M_data[row][col] = matrix.data[row][col] / col_sum

    # Build the Google Matrix (G) with Damping Factor (d)
    teleport_prob = (1.0 - d) / n
    G_data = []
    for row in range(n):
        g_row = []
        for col in range(n):
            val = (d * M_data[row][col]) + teleport_prob
            g_row.append(val)
        G_data.append(g_row)
        
    G = Matrix(G_data)
    
    # Run your existing Power Iteration function
    eigenvalue, eigenvector = power_iteration(G, max_iter=max_iter, tol=tol)
    
    # Extract raw scores and calculate their sum
    raw_scores = []
    total = 0.0
    for row in eigenvector.data:
        score = row[0]
        raw_scores.append(score)
        total += score
        
    # Normalize the scores so they add up to 1.0
    final_ranks = []
    for score in raw_scores:
        normalized_score = round(score / total, 4)
        final_ranks.append(normalized_score)
        
    return final_ranks

if __name__ == "__main__":
    # Iterative tests
    A = Matrix([[1, 2, 5], [2, 3, 1], [1, 4, 2]])
    B = Matrix([[2, 0], [4, 1]])
 
    print(A.is_square())
    print(determinant(A))
    print(invert_matrix(A))
    print(transpose(A))
        






