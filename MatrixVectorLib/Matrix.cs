namespace MatrixVectorLib;

public static class Matrix
{
    public static double[,] Sum(double[,] mat1, double[,] mat2)
    {
        if (mat1.GetLength(0) != mat2.GetLength(0) || mat1.GetLength(1) != mat2.GetLength(1))
        {
            throw new ArgumentException("Матрицы должны быть одинакового размера.");
        }
        double[,] result = new double[mat1.GetLength(0), mat1.GetLength(1)];
        for (int i = 0; i < mat1.GetLength(0); i++)
        {
            for (int j = 0; j < mat1.GetLength(1); j++)
            {
                result[i, j] = mat1[i, j] + mat2[i, j];
            }
        }
        return result;
    }

    public static double[,] Sub(double[,] mat1, double[,] mat2)
    {
        if (mat1.GetLength(0) != mat2.GetLength(0) || mat1.GetLength(1) != mat2.GetLength(1))
        {
            throw new ArgumentException("Матрицы должны быть одинакового размера.");
        }
        double[,] result = new double[mat1.GetLength(0), mat1.GetLength(1)];
        for (int i = 0; i < mat1.GetLength(0); i++)
        {
            for (int j = 0; j < mat1.GetLength(1); j++)
            {
                result[i, j] = mat1[i, j] - mat2[i, j];
            }
        }
        return result;
    }

    public static double[,] Multiply(double[,] mat1, double[,] mat2)
    {
        if (mat1.GetLength(1) != mat2.GetLength(0))
        {
            throw new ArgumentException("Количество столбцов первый матрицы должно быть равен количество строк второй матрицы.");
        }
        double[,] result = new double[mat1.GetLength(0), mat1.GetLength(1)];
        for (int i = 0; i < mat1.GetLength(0); i++)
        {
            for (int j = 0; j < mat1.GetLength(1); j++)
            {
                double sum = 0;
                for (int k = 0; k < mat1.GetLength(0); k++)
                {
                    sum += (mat1[i, k] * mat2[k, j]);
                }

                result[i, j] = sum;
            }
        }
        return result;
    }

    public static double[] MultiplyMatrixVector(double[,] mat1, double[] mas)
    {
        if (mat1.GetLength(1) != mas.Length)
        {
            throw new ArgumentException("Количество столбцов матрицы должно быть равно количеству элементов вектора.");
        }
        double[] result = new double[mat1.GetLength(0)];
        for (int i = 0; i < mat1.GetLength(0); i++)
        {
            double sum = 0;
            for (int j = 0; j < mat1.GetLength(1); j++)
            {
                sum += mat1[i, j] * mas[j];
            }
            result[i] = sum;
        }
        return result;
    }

    public static double[,] Transposition(double[,] mat1)
    {
        double[,] result = new double[mat1.GetLength(1), mat1.GetLength(0)];
        for (int i = 0; i < mat1.GetLength(0); i++)
        {
            for (int j = 0; j < mat1.GetLength(1); j++)
            {
                result[j, i] = mat1[i, j];
            }
        }
        return result;
    }

    public static double Determinant(double[,] mat)
    {
        int n = mat.GetLength(0);
        if (n != mat.GetLength(1))
            throw new ArgumentException("Матрица должна быть квадратной");

        double[,] temp = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                temp[i, j] = mat[i, j];

        double det = 1;

        for (int i = 0; i < n; i++)
        {
            if (Math.Abs(temp[i, i]) < 1e-9)
            {
                bool swapped = false;
                for (int k = i + 1; k < n; k++)
                {
                    if (Math.Abs(temp[k, i]) > 1e-9)
                    {
                        for (int j = 0; j < n; j++)
                        {
                            double t = temp[i, j];
                            temp[i, j] = temp[k, j];
                            temp[k, j] = t;
                        }
                        det *= -1; // Перестановка строк меняет знак определителя
                        swapped = true;
                        break;
                    }
                }
                if (!swapped)
                    return 0; // Если не нашли ненулевой элемент, определитель = 0
            }

            for (int j = i + 1; j < n; j++)
            {
                double f = temp[j, i] / temp[i, i];
                for (int k = i; k < n; k++)
                {
                    temp[j, k] -= f * temp[i, k];
                }
            }
        }

        for (int i = 0; i < n; i++)
            det *= temp[i, i];

        return det;
    }

    public static double adj_Matrix(double[,] mat, int a, int b)
    {
        int row = mat.GetLength(0) - 1;
        int col = mat.GetLength(1) - 1;
        double[,] newMat = new double[row, col];
        int n_i = 0;
        for (int i = 0; i < mat.GetLength(0); i++)
        {
            if (i == a) continue;
            int n_j = 0;
            for (int j = 0; j < mat.GetLength(1); j++)
            {
                if (j == b) continue;
                newMat[n_i, n_j] = mat[i, j];
                n_j++;
            }
            n_i++;
        }

        double dop = Math.Pow(-1, a + b) * Determinant(newMat);
        return dop;
    }

    public static double[,] inverseMatrix(double[,] mat)
    {
        int n = mat.GetLength(0);

        if (n != mat.GetLength(1))
        {
            throw new ArgumentException("Матрица не квадратная");
        }

        double determinant = Determinant(mat);
        if (Math.Abs(determinant) < 1e-9)
        {
            throw new ArgumentException("Матрица вырожденная, обратной нет");
        }

        double[,] copyMat = new double[n, n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                copyMat[i, j] = mat[i, j];

        double[,] newmat = new double[n, n];

        for (int i = 0; i < mat.GetLength(0); i++)
        {
            for (int j = 0; j < mat.GetLength(1); j++)
            {
                newmat[i, j] = copyMat[i, j];
            }
        }

        for (int i = 0; i < n; i++)
        {
            for (int j = 0; j < n; j++)
            {
                copyMat[i, j] = adj_Matrix(newmat, i, j);
            }
        }

        copyMat = Transposition(copyMat);

        for (int i = 0; i < mat.GetLength(0); i++)
        {
            for (int j = 0; j < mat.GetLength(1); j++)
            {
                copyMat[i, j] /= determinant;
            }
        }
        return copyMat;
    }

    public static int RangMatrix(double[,] mat)
    {
        int rows = mat.GetLength(0);
        int cols = mat.GetLength(1);

        int min = Math.Min(rows, cols);

        for (int i = 0; i < min; i++)
        {
            if (Math.Abs(mat[i, i]) < 1e-9)
            {
                for (int r = i + 1; r < rows; r++)
                {
                    if (Math.Abs(mat[r, i]) > 1e-9)
                    {
                        for (int c = 0; c < cols; c++)
                        {
                            double temp = mat[i, c];
                            mat[i, c] = mat[r, c];
                            mat[r, c] = temp;
                        }
                        break;
                    }
                }
            }

            double a = mat[i, i];

            if (Math.Abs(a) < 1e-9)
                continue;
            for (int j = i + 1; j < rows; j++)
            {
                double b = mat[j, i];
                for (int k = i; k < cols; k++)
                {
                    mat[j, k] = mat[j, k] - mat[i, k] * b / a;
                }
            }
        }

        int rang = 0;
        for (int i = 0; i < rows; i++)
        {
            bool zeroRow = true;
            for (int j = 0; j < cols; j++)
            {
                if (Math.Abs(mat[i, j]) > 1e-9)
                {
                    zeroRow = false;
                    break;
                }
            }
            if (!zeroRow)
                rang++;
        }

        return rang;
    }

    public static void ShowMatrix(double[,] result)
    {
        for (int i = 0; i < result.GetLength(0); i++)
        {
            for (int j = 0; j < result.GetLength(1); j++)
            {
                Console.Write(result[i, j] + "    ");
            }
            Console.WriteLine();
        }
    }
}
