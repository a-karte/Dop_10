using System;
using System.Collections.Generic;
using System.ComponentModel;
using System.Data;
using System.Drawing;
using System.Linq;
using System.Text;
using System.Threading.Tasks;
using System.Windows.Forms;

namespace lab10really
{
    public partial class Form1 : Form
    {
        int N = 3;                        // розмірність СНР

        // Робочі масиви (1-базова нумерація, тому розмір 4 для N=3)
        public double[,] Ja = new double[4, 4]; // матриця Якобі
        public double[] X0 = new double[4];     // вектор початкових умов
        public double[] F = new double[4];      // вектор лівої частини СНР
        public double[] Dx = new double[4];     // вектор нев'язки
        public double[] Fp = new double[4];     // робочий вектор

        // Для LU-розкладу (метод Ньютона-Рафсона)
        public double[,] L = new double[4, 4];
        public double[,] U = new double[4, 4];

        public Form1()
        {
            InitializeComponent();
        }

        private void Form1_Load(object sender, EventArgs e)
        {
            X_vector_dgv.RowCount = N;
            X_vector_dgv.ColumnCount = 1;

            dataGridView1.RowCount = N;
            dataGridView1.ColumnCount = 1;

            numericUpDown1.Value = N;
        }

        // ---------- Обчислення матриці Якобі (чисельні похідні) ----------

        public double[,] Jacob(double[] X) // метод для обчислення значень матриці Якобі Ja
        {
            int i, j;
            FM(X, ref F); // значення F на незбуреному векторі X

            for (j = 1; j <= N; j++)
            {
                X[j] = X[j] + 0.000001D;   // збурення j-ї компоненти
                FM(X, ref Fp);

                for (i = 1; i <= N; i++)
                    Ja[i, j] = (Fp[i] - F[i]) / 0.000001D;

                X[j] = X[j] - 0.000001D;   // зняття збурення
            }

            return Ja;
        }

        // ---------- Вектор функцій F(X) ----------

        public void FM(double[] X, ref double[] f)
        {
            // Тестова система з методички:
            // f1 = x1 + e^(x1-1) + (x2 + x3)^2 - 27
            // f2 = x1 * e^(x2-2) + x3^2 - 10
            // f3 = x3 + sin(x2-2) + x2^2 - 7
            f[1] = X[1] + Math.Exp(X[1] - 1.0D) + (X[2] + X[3]) * (X[2] + X[3]) - 27.0D;
            f[2] = X[1] * Math.Exp(X[2] - 2.0D) + X[3] * X[3] - 10.0D;
            f[3] = X[3] + Math.Sin(X[2] - 2.0D) + X[2] * X[2] - 7.0D;
        }

        // ---------- Звичайний Гаус (для класичного методу Ньютона) ----------

        bool Gauss(double[,] A, double[] B, int N, double[] X, ref double det)
        {
            double temp, R;
            int rangA = N;

            // прямий хід
            for (int Y_number = 1; Y_number < N; Y_number++)
            {
                temp = A[Y_number, Y_number];

                if (Math.Abs(temp) < 1E-10)
                {
                    MessageBox.Show("Нульовий елемент на діагоналі!");
                    return false;
                }

                B[Y_number] /= temp;
                for (int i = 1; i <= N; i++)
                    A[Y_number, i] /= temp;

                for (int i = Y_number + 1; i <= N; i++)
                {
                    temp = A[i, Y_number];
                    B[i] = (B[Y_number] * temp) - B[i];

                    for (int j = 1; j <= N; j++)
                        A[i, j] = (A[Y_number, j] * temp) - A[i, j];
                }
            }

            // визначник
            det = A[1, 1];
            for (int i = 2; i <= N; i++)
                det *= A[i, i];

            if (rangA < N)
            {
                MessageBox.Show("Система має безліч розв'язків!");
                return false;
            }

            if (Math.Abs(det) <= 1E-7)
            {
                MessageBox.Show("Система вироджена!");
                return false;
            }

            // зворотній хід
            if (Math.Abs(A[N, N]) < 1E-10)
            {
                MessageBox.Show("Нульовий елемент на діагоналі при зворотному ході!");
                return false;
            }

            X[N] = B[N] / A[N, N];
            for (int i = N - 1; i >= 1; i--)
            {
                R = B[i];
                for (int j = i + 1; j <= N; j++)
                    R -= A[i, j] * X[j];
                X[i] = R;
            }

            return true;
        }

        // ---------- LU-розклад (Decomp) для фіксованої матриці Якобі ----------

        bool LU_Decomp(double[,] A, int n, double[,] L, double[,] U)
        {
            const double EPS = 1e-12;

            // обнулити L і U
            for (int i = 1; i <= n; i++)
                for (int j = 1; j <= n; j++)
                {
                    L[i, j] = 0.0;
                    U[i, j] = 0.0;
                }

            for (int i = 1; i <= n; i++)
            {
                // U(i,j)
                for (int j = i; j <= n; j++)
                {
                    double sum = 0.0;
                    for (int k = 1; k <= i - 1; k++)
                        sum += L[i, k] * U[k, j];

                    U[i, j] = A[i, j] - sum;
                }

                if (Math.Abs(U[i, i]) < EPS)
                {
                    MessageBox.Show("Неможливо виконати LU-розклад (нульовий елемент на діагоналі).");
                    return false;
                }

                L[i, i] = 1.0;   // одинична діагональ L

                // L(j,i)
                for (int j = i + 1; j <= n; j++)
                {
                    double sum = 0.0;
                    for (int k = 1; k <= i - 1; k++)
                        sum += L[j, k] * U[k, i];

                    L[j, i] = (A[j, i] - sum) / U[i, i];
                }
            }

            return true;
        }

        // ---------- Розв'язання L*U*X = B (Solve) ----------

        void LU_Solve(double[,] L, double[,] U, int n, double[] B, double[] X)
        {
            double[] Y = new double[4];

            // прямий хід: L*Y = B
            for (int i = 1; i <= n; i++)
            {
                double sum = 0.0;
                for (int j = 1; j <= i - 1; j++)
                    sum += L[i, j] * Y[j];

                // діагональ L = 1, тому просто B - sum
                Y[i] = B[i] - sum;
            }

            // зворотній хід: U*X = Y
            for (int i = n; i >= 1; i--)
            {
                double sum = 0.0;
                for (int j = i + 1; j <= n; j++)
                    sum += U[i, j] * X[j];

                X[i] = (Y[i] - sum) / U[i, i];
            }
        }

        // ---------- Класичний метод Ньютона (з повною переобчислюваною Якобі) ----------

        private int NewtonClassic(double eps, int KMax, double[] Xcur)
        {
            // Xcur містить початкове наближення на вході й розв’язок на виході
            for (int k = 1; k <= KMax; k++)
            {
                FM(Xcur, ref F);
                Jacob(Xcur); // заповнює Ja

                // копії для Гауса
                double[,] Ja_copy = new double[4, 4];
                double[] F_copy = new double[4];

                for (int i = 1; i <= N; i++)
                {
                    F_copy[i] = -F[i]; // у систему передаємо -F
                    for (int j = 1; j <= N; j++)
                        Ja_copy[i, j] = Ja[i, j];
                }

                double det = 0.0;
                if (!Gauss(Ja_copy, F_copy, N, Dx, ref det))
                    return -1; // помилка

                double dxmax = 0.0;
                for (int i = 1; i <= N; i++)
                {
                    Xcur[i] = Xcur[i] + Dx[i];
                    if (Math.Abs(Dx[i]) > dxmax)
                        dxmax = Math.Abs(Dx[i]);
                }

                if (dxmax < eps)
                    return k;
            }

            return -1; // не збігся за KMax
        }

        // ---------- Метод Ньютона-Рафсона (фіксована Якобі, LU-розклад) ----------

        private int NewtonRaphsonFixedJacobian(double eps, int KMax, double[] Xcur)
        {
            // 1) Обчислюємо матрицю Якобі тільки один раз при X0
            Jacob(Xcur); // поле Ja заповнене

            // Скопіювати Ja в окрему матрицю J0, яку будемо розкладати
            double[,] J0 = new double[4, 4];
            for (int i = 1; i <= N; i++)
                for (int j = 1; j <= N; j++)
                    J0[i, j] = Ja[i, j];

            // 2) Decomp: прямий хід (LU-розклад) поза циклом по k
            if (!LU_Decomp(J0, N, L, U))
                return -1;

            // 3) Ітерації Ньютона-Рафсона з фіксованою матрицею Якобі
            for (int k = 1; k <= KMax; k++)
            {
                FM(Xcur, ref F);

                // праві частини: J0 * Dx = -F
                double[] B = new double[4];
                for (int i = 1; i <= N; i++)
                    B[i] = -F[i];

                // Solve: L*U*Dx = B
                LU_Solve(L, U, N, B, Dx);

                double dxmax = 0.0;
                for (int i = 1; i <= N; i++)
                {
                    Xcur[i] = Xcur[i] + Dx[i];
                    if (Math.Abs(Dx[i]) > dxmax)
                        dxmax = Math.Abs(Dx[i]);
                }

                if (dxmax < eps)
                    return k;
            }

            return -1;
        }

        // ---------- Обробник кнопки "Розв'язати" ----------

        private void button1_Click(object sender, EventArgs e)
        {
            double Eps = Convert.ToDouble(textBox1.Text);
            int KMax = Convert.ToInt32(textBox2.Text);

            // Зчитуємо початкові умови X0 з dataGridView1
            for (int i = 0; i < N; i++)
            {
                if (dataGridView1[0, i].Value != null)
                    X0[i + 1] = Convert.ToDouble(dataGridView1[0, i].Value);
                else
                    X0[i + 1] = 0.0;
            }

            // ----- 1) Класичний метод Ньютона -----
            double[] X_Newton = new double[4];
            for (int i = 1; i <= N; i++)
                X_Newton[i] = X0[i];

            int iterClassic = NewtonClassic(Eps, KMax, X_Newton);

            if (iterClassic <= 0)
            {
                MessageBox.Show("Класичний метод Ньютона не збігся за " + KMax + " ітерацій");
                return;
            }

            // Виводимо розв'язок та кількість ітерацій класичного методу
            textBox3.Text = iterClassic.ToString();
            for (int i = 0; i < N; i++)
                X_vector_dgv[0, i].Value = X_Newton[i + 1].ToString("F6");

            // ----- 2) Метод Ньютона-Рафсона з LU та фіксованою Якобі -----
            double[] X_Raphson = new double[4];
            for (int i = 1; i <= N; i++)
                X_Raphson[i] = X0[i];

            int iterRaphson = NewtonRaphsonFixedJacobian(Eps, KMax, X_Raphson);

            if (iterRaphson <= 0)
            {
                MessageBox.Show("Метод Ньютона-Рафсона (з LU) не збігся за " + KMax + " ітерацій");
            }
            else
            {
                // Порівняння кількості ітерацій (вимога додаткового завдання)
                string cmp =
                    $"Класичний метод Ньютона: {iterClassic} ітерацій.\n" +
                    $"Метод Ньютона-Рафсона (фіксована Якобі + LU): {iterRaphson} ітерацій.";

                // В консоль (можна дивитись у вікні Output)
                Console.WriteLine("Порівняння методів:");
                Console.WriteLine(cmp);

                // І додатково в MessageBox
                MessageBox.Show("Порівняння методів:\n" + cmp,
                                "Порівняння кількості ітерацій",
                                MessageBoxButtons.OK,
                                MessageBoxIcon.Information);
            }
        }

        private void numericUpDown1_ValueChanged(object sender, EventArgs e)
        {
            N = Convert.ToInt16(numericUpDown1.Value);

            dataGridView1.RowCount = N;
            X_vector_dgv.RowCount = N;
        }

        private void button3_Click(object sender, EventArgs e)
        {
            Close();
        }
    }
}
