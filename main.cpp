/* پروژه درس ساختمان داده
 * موضوع: محاسبه دترمینان با روش بسط لاپلاس + بررسی پیچیدگی
 *زهرا زارع موگهی
 *4043333033
 */

#include <iostream>
#include <vector>
#include <chrono>
#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <string>
#include <algorithm>


using namespace std;

typedef vector<vector<long long>> Matrix;

// تعداد ضرب هایی که انجام میشه را اینجا میشمارم تا بعدا با فرمول مقایسه کنم
long long mulCount = 0;

/* زیرماتریس (minor):
 * سطر اول و ستون col رو حذف میکنه و ماتریس (n-1)*(n-1) برمیگردونه
 */
Matrix getMinor(const Matrix &a, int col)
{
    int n = a.size();
    Matrix m(n - 1, vector<long long>(n - 1));

    for (int i = 1; i < n; i++)
    {
        int c = 0; // اندیس ستون توی ماتریس جدید
        for (int j = 0; j < n; j++)
        {
            if (j == col)
                continue;
            m[i - 1][c] = a[i][j];
            c++;
        }
    }
    return m;
}

/*دترمینان با بسط لاپلاس روی سطر اول:
 *   det(A) = sum( (-1)^j * a[0][j] * det(M_j) )   برای j از 0 تا n-1
 */
long long determinant(const Matrix &a)
{
    int n = a.size();

    // حالت پایه: ماتریس 1*1 دترمینانش همون خود عدده
    if (n == 1)
        return a[0][0];

    long long result = 0;
    for (int j = 0; j < n; j++)
    {
        long long sign = (j % 2 == 0) ? 1 : -1;   // علامت (-1)^(0+j)
        Matrix m = getMinor(a, j);
        result += sign * a[0][j] * determinant(m);
        mulCount++;       //  ضرب: a[0][j] * det(minor)
    }
    return result;
}

/* فرمول تعداد ضرب ها (برای چک کردن شمارنده):
 *   M(1) = 0
 *   M(n) = n * M(n-1) + n
 */
long long expectedMul(int n)
{
    long long m = 0;
    for (int k = 2; k <= n; k++)
        m = k * m + k;
    return m;
}

long long factorial(int n)
{
    long long f = 1;
    for (int i = 2; i <= n; i++)
        f *= i;
    return f;
}

/* برای تست درستی: حذف گاوس با double
 * (فقط برای مقایسه با جواب خودم استفاده میشه، جزو روش اصلی نیست)
 */
double gaussDet(const Matrix &a)
{
    int n = a.size();
    vector<vector<double>> m(n, vector<double>(n));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            m[i][j] = (double)a[i][j];

    double d = 1;
    for (int i = 0; i < n; i++)
    {
        int p = i;
        for (int r = i + 1; r < n; r++)
            if (fabs(m[r][i]) > fabs(m[p][i]))
                p = r;

        if (fabs(m[p][i]) < 1e-12)
            return 0;

        if (p != i)
        {
            swap(m[p], m[i]);
            d = -d;
        }

        d *= m[i][i];
        for (int r = i + 1; r < n; r++)
        {
            double f = m[r][i] / m[i][i];
            for (int c = i; c < n; c++)
                m[r][c] -= f * m[i][c];
        }
    }
    return d;
}

Matrix randomMatrix(int n)
{
    Matrix a(n, vector<long long>(n));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            a[i][j] = rand() % 19 - 9;    // عدد بین -9 تا 9
    return a;
}


int main()
{
    srand(12345);

    // تست های دستی با جواب معلوم
    int passed = 0, total = 0;

    auto check = [&](const Matrix &a, long long expected, const string &name) {
        total++;
        mulCount = 0;   //ریست شمارنده
        long long got = determinant(a);
        if (got == expected)
        {
            passed++;
            cout << "[OK]   " << name << " = " << got << endl;
        }
        else
        {
            cout << "[FAIL] " << name << " got " << got << " expected " << expected << endl;
        }
    };

    check({{5}}, 5, "1x1");
    check({{1,2}, {3,4}}, -2, "2x2");
    check({{2,0,1}, {1,3,2}, {1,1,1}}, 0, "3x3 (zero det)");
    check({{6,1,1}, {4,-2,5}, {2,8,7}}, -306, "3x3");
    check({{1,0,0}, {0,1,0}, {0,0,1}}, 1, "identity 3x3");
    check({{1,2,3}, {2,4,6}, {5,7,9}}, 0, "dependent rows");
    check({{0,1}, {1,0}}, -1, "swap matrix");
    check({{2,0,0,0}, {0,3,0,0}, {0,0,4,0}, {0,0,0,5}}, 120, "diagonal 4x4");
    check({{1,2,3,4}, {5,6,7,8}, {2,6,4,8}, {3,1,1,2}}, 72, "4x4");
    check({{1,2,3,4,5}, {2,3,4,5,6}, {3,4,5,6,7}, {4,5,6,7,8}, {5,6,7,8,9}}, 0, "5x5 dependent rows");

    //  تست تصادفی: مقایسه با حذف گاوس
    int randomTests = 0, randomOk = 0;
    for (int n = 1; n <= 7; n++)
    {
        for (int t = 0; t < 100; t++)
        {
            Matrix a = randomMatrix(n);
            mulCount = 0;
            long long mine = determinant(a);
            double ref = gaussDet(a);
            randomTests++;
            double tol = 1e-9 * max(1.0, fabs(ref));
            if (fabs((double)mine - ref) < tol)
                randomOk++;
            else
                cout << "[FAIL] random test n=" << n << endl;
        }
    }
    cout << "\nrandom tests: " << randomOk << "/" << randomTests << " passed" << endl;
    cout << "manual tests: " << passed << "/" << total << " passed\n" << endl;

    //  بررسی پیچیدگی
    cout << left << setw(4) << "n" << setw(14) << "mults" << setw(14) << "formula"
         << setw(14) << "n!" << setw(12) << "mults/n!" << "time(ms)" << endl;

    for (int n = 1; n <= 10; n++)
    {
        Matrix a = randomMatrix(n);
        mulCount = 0;

        auto start = chrono::high_resolution_clock::now();
        determinant(a);
        auto end = chrono::high_resolution_clock::now();
        double ms = chrono::duration<double, milli>(end - start).count();

        cout << left << setw(4) << n << setw(14) << mulCount << setw(14) << expectedMul(n)
             << setw(14) << factorial(n) << setw(12) << fixed << setprecision(4)
             << (double)mulCount / factorial(n) << setprecision(3) << ms << endl;

        if (mulCount != expectedMul(n))
            cout << "  ^ شمارنده با فرمول نمیخونه!" << endl;
    }

    return 0;
}

/*
 *          یادداشت ها و تحلیل پیچیدگی
 *
 * 1) ایده روش
 *    دترمینان ماتریس n*n رو به n تا دترمینان (n-1)*(n-1) میشکنیم:
 *        det(A) = sum_{j=0}^{n-1} (-1)^j * a[0][j] * det(M_j)
 *    M_j یعنی ماتریسی که سطر اول و ستون j ام حذف شده.
 *    توی حالت 1*1 مستقیم خود درایه جواب هست (شرط توقف بازگشت).
 *
 * 2) پیچیدگی زمانی
 *    هر فراخوانی n تا فراخوانی بازگشتی روی ماتریس (n-1) داره و
 *    ساختن هر زیرماتریس هم O(n^2) هزینه داره. پس:
 *        T(n) = n * T(n-1) + O(n^2)
 *    اگه دو طرف رو بر n! تقسیم کنیم:
 *        T(n)/n! = T(n-1)/(n-1)! + n^2/n!
 *    سری مجموع n^2/n! همگراست (به یه عدد ثابت میرسه) پس T(n)/n! کراندار هست:
 *        T(n) = Theta(n!)
 *
 * 3) تعداد دقیق ضرب ها
 *    M(1) = 0 ,  M(n) = n*M(n-1) + n
 *    جواب: M(n) = n! * (1/1! + 1/2! + ... + 1/(n-1)!)
 *    وقتی n بزرگ بشه مجموع به (e-1) نزدیک میشه یعنی M(n) تقریبا 1.718 * n!
 *    (توی جدول خروجی ستون mults/n! به همین عدد نزدیک میشه)
 *    مقادیر: n=2 -> 2 ، n=3 -> 9 ، n=4 -> 40 ، n=5 -> 205
 *
 * 4) پیچیدگی فضایی
 *    عمق بازگشت n هست و توی هر سطح یه زیرماتریس k*k ذخیره میشه:
 *        n^2 + (n-1)^2 + ... + 1 = O(n^3)
 *    (اگه به جای کپی کردن زیرماتریس از آرایه علامت گذاری ستون ها استفاده کنیم
 *    فضای اضافه O(n) میشه.)
 *
 * 5) مقایسه با روش های دیگه
 *    - بسط لاپلاس: Theta(n!)
 *    - حذف گاوس: O(n^3)
 *    برای n=20 بسط لاپلاس حدود 20! = 2.4 * 10^18 عملیات لازم داره
 *    و عملا قابل اجرا نیست، ولی گاوس در کسری از ثانیه جواب میده.
 *    پس بسط لاپلاس فقط برای ماتریس های کوچیک مناسبه.
 *
 * 6)  سرریز
 *    از long long استفاده کردم. برای درایه های کوچیک و n حدود 10 مشکلی نیست،
 *    ولی برای n و اعداد بزرگتر ممکنه سرریز بشه.
 *
 * 7) نتیجه تست ها
 *    تست های دستی (ماتریس های معلوم) و 700 تست تصادفی با حذف گاوس مقایسه شد
 *    و همه درست بودن. تعداد ضرب های شمارش شده هم دقیقا با فرمول M(n) یکی بود.
 *    در انجام تست ها و نوشتن توضیحات برای کامل بودن از هوش مصنوعی استفاده شد
 */
