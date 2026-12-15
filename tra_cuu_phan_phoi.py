"""Tra cứu các phân phối trong giáo trình Xác suất Thống kê.

Cài thư viện: python -m pip install scipy
Chạy: python tra_cuu_phan_phoi.py
"""

from bisect import bisect_left, bisect_right
from math import ceil, floor, isfinite, nextafter

try:
    from scipy import stats
except ModuleNotFoundError as error:
    if error.name != "scipy":
        raise
    raise SystemExit("Cần cài SciPy bằng lệnh: python -m pip install scipy") from None


class FiniteUniform:
    """Phân phối đều trên một tập hữu hạn các giá trị phân biệt."""

    def __init__(self, values):
        self.values = sorted(values)

    def pmf(self, x):
        return int(x in self.values) / len(self.values)

    def cdf(self, x):
        return bisect_right(self.values, x) / len(self.values)

    def sf(self, x):
        return (len(self.values) - bisect_right(self.values, x)) / len(self.values)

    def ppf(self, q):
        size = len(self.values)
        # So sánh với các CDF giống hệt như khi tra xác suất bên trái.
        cdf_values = [i / size for i in range(1, size + 1)]
        return self.values[bisect_left(cdf_values, q)]


def read_number(prompt, *, integer=False, valid=None, default=None):
    suffix = f" [{default}]" if default is not None else ""
    while True:
        raw = input(f"{prompt}{suffix}: ").strip()
        if not raw and default is not None:
            return default
        try:
            value = int(raw) if integer else float(raw.replace(",", "."))
            if (not integer and not isfinite(value)) or (
                valid is not None and not valid(value)
            ):
                raise ValueError
        except ValueError:
            print("Giá trị không hợp lệ. Hãy nhập lại theo điều kiện trên.")
        else:
            return value


def read_finite_uniform():
    while True:
        raw = input("Các giá trị đồng khả năng (ngăn cách bằng dấu ;): ")
        try:
            values = [float(item.strip().replace(",", ".")) for item in raw.split(";")]
            if not all(map(isfinite, values)) or len(set(values)) != len(values):
                raise ValueError
        except ValueError:
            print("Hãy nhập các số hữu hạn, phân biệt. Ví dụ: 0; 1,5; 3")
        else:
            return FiniteUniform(values)


def probability(prompt="Xác suất p (0 ≤ p ≤ 1)"):
    return read_number(prompt, valid=lambda value: 0 <= value <= 1)


def positive(prompt, default=None):
    return read_number(prompt, valid=lambda value: value > 0, default=default)


def binomial():
    n = read_number("Số phép thử n (số nguyên ≥ 0)", integer=True, valid=lambda n: n >= 0)
    return stats.binom(n, probability())


def hypergeometric():
    total = read_number("Kích thước tổng thể N (số nguyên > 0)",
                        integer=True, valid=lambda value: value > 0)
    successes = read_number("Số thành công K trong tổng thể (0 ≤ K ≤ N)",
                            integer=True, valid=lambda k: 0 <= k <= total)
    draws = read_number("Số lượt rút n không hoàn lại (0 ≤ n ≤ N)",
                        integer=True, valid=lambda n: 0 <= n <= total)
    return stats.hypergeom(total, successes, draws)


def continuous_uniform():
    a = read_number("Cận dưới a")
    b = read_number("Cận trên b (b > a)", valid=lambda b: b > a and isfinite(b - a))
    return stats.uniform(loc=a, scale=b - a)


def normal():
    mean = read_number("Trung bình μ", default=0)
    std = positive("Độ lệch chuẩn σ (σ > 0)", default=1)
    return stats.norm(loc=mean, scale=std)


DISTRIBUTIONS = {
    "1": ("Đều rời rạc", True, read_finite_uniform),
    "2": ("Bernoulli", True, lambda: stats.bernoulli(probability())),
    "3": ("Nhị thức (Binomial)", True, binomial),
    "4": ("Siêu bội (Hypergeometric)", True, hypergeometric),
    "5": ("Poisson", True, lambda: stats.poisson(
        read_number("Số sự kiện kỳ vọng λ (λ ≥ 0)", valid=lambda x: x >= 0))),
    "6": ("Đều liên tục", False, continuous_uniform),
    "7": ("Chuẩn (Normal, mặc định N(0, 1))", False, normal),
    "8": ("Mũ (Exponential)", False, lambda: stats.expon(
        scale=1 / positive("Tốc độ λ (λ > 0)"))),
    "9": ("Student t", False, lambda: stats.t(positive("Bậc tự do df (df > 0)"))),
    "10": ("Chi-bình phương (χ²)", False, lambda: stats.chi2(
        positive("Bậc tự do df (df > 0)"))),
    "11": ("Fisher F", False, lambda: stats.f(
        positive("Bậc tự do tử số df1 (df1 > 0)"),
        positive("Bậc tự do mẫu số df2 (df2 > 0)"))),
}


def tail_cutoff(dist, x, discrete, *, exclude=False):
    """Đổi ngưỡng về số nguyên với các phân phối đếm."""
    if not discrete:
        return x
    if isinstance(dist, FiniteUniform):
        return nextafter(x, float("-inf")) if exclude else x
    return float(ceil(x) - 1 if exclude else floor(x))


def interval_probability(dist, low, high, discrete):
    below = tail_cutoff(dist, low, discrete, exclude=True)
    high = tail_cutoff(dist, high, discrete)
    left = dist.cdf(below)
    if left > 0.5:
        return max(0.0, dist.sf(below) - dist.sf(high))
    return max(0.0, dist.cdf(high) - left)


def quantile_rows(dist, discrete):
    tails = (0.25, 0.10, 0.05, 0.025, 0.01, 0.005, 0.001)
    for tail in tails:
        if discrete:
            p = 1 - tail
            q = dist.ppf(p)
            yield p, q, dist.sf(q)
        else:
            yield tail, dist.ppf(tail), dist.isf(tail)


def show_quantile_table(dist, discrete):
    if discrete:
        print("q là giá trị nhỏ nhất trong miền sao cho P(X ≤ q) ≥ p.")
        print("Phân phối rời rạc có thể cho P(X > q) khác 1 − p.")
        headings = ("p", "q", "P(X > q)")
    else:
        print("q trái thỏa P(X ≤ q trái) = α; q phải thỏa P(X ≥ q phải) = α.")
        headings = ("α", "q trái", "q phải")
    print(f"{headings[0]:>9} {headings[1]:>16} {headings[2]:>16}")
    for level, first, second in quantile_rows(dist, discrete):
        print(f"{level:>9.3f} {first:>16.10g} {second:>16.10g}")


def lookup(dist, discrete):
    while True:
        print("\n1. P(X ≤ x), đuôi trái")
        print("2. P(X ≥ x), đuôi phải")
        print("3. P(a ≤ X ≤ b)")
        print("4. P(X = x)" if discrete else "4. Mật độ f(x)")
        print("5. Phân vị theo xác suất tích lũy p")
        print("6. Bảng phân vị và giá trị tới hạn")
        if discrete:
            print("7. P(X > x), đuôi phải không gồm x")
            print("8. P(X < x), đuôi trái không gồm x")
        else:
            print("7. p-value hai phía theo hai đuôi bằng nhau")
        print("0. Đổi phân phối")
        choice = input("Chọn phép tra: ").strip()

        if choice == "0":
            return
        if choice == "1":
            x = read_number("x")
            print(f"P(X ≤ {x:g}) = {dist.cdf(tail_cutoff(dist, x, discrete)):.10g}")
        elif choice == "2":
            x = read_number("x")
            cutoff = tail_cutoff(dist, x, discrete, exclude=True)
            print(f"P(X ≥ {x:g}) = {dist.sf(cutoff):.10g}")
        elif choice == "3":
            low = read_number("Cận dưới a")
            high = read_number("Cận trên b (b ≥ a)", valid=lambda b: b >= low)
            result = interval_probability(dist, low, high, discrete)
            print(f"P({low:g} ≤ X ≤ {high:g}) = {result:.10g}")
        elif choice == "4":
            x = read_number("x")
            if discrete:
                print(f"P(X = {x:g}) = {dist.pmf(x):.10g}")
            else:
                print(f"f({x:g}) = {dist.pdf(x):.10g}; P(X = {x:g}) = 0")
        elif choice == "5":
            p = read_number("Xác suất tích lũy p (0 < p < 1)", valid=lambda p: 0 < p < 1)
            print(f"Phân vị q = {dist.ppf(p):.10g}")
        elif choice == "6":
            show_quantile_table(dist, discrete)
        elif choice == "7" and discrete:
            x = read_number("x")
            print(f"P(X > {x:g}) = {dist.sf(tail_cutoff(dist, x, discrete)):.10g}")
        elif choice == "8" and discrete:
            x = read_number("x")
            cutoff = tail_cutoff(dist, x, discrete, exclude=True)
            print(f"P(X < {x:g}) = {dist.cdf(cutoff):.10g}")
        elif choice == "7" and not discrete:
            x = read_number("Giá trị quan sát của thống kê kiểm định")
            result = 2 * min(dist.cdf(x), dist.sf(x))
            print(f"p hai phía = 2 × min(P(X ≤ x), P(X ≥ x)) = {min(1.0, result):.10g}")
        else:
            print("Lựa chọn không hợp lệ.")


def main():
    print("TRA CỨU PHÂN PHỐI XÁC SUẤT")
    print("Có thể nhập số thập phân bằng dấu . hoặc dấu ,")
    while True:
        print("\nChọn phân phối")
        for key, (name, _, _) in DISTRIBUTIONS.items():
            print(f"{key:>2}. {name}")
        print(" 0. Thoát")
        choice = input("Mã phân phối: ").strip()
        if choice == "0":
            return
        if choice not in DISTRIBUTIONS:
            print("Lựa chọn không hợp lệ.")
            continue

        name, discrete, create = DISTRIBUTIONS[choice]
        print(f"\n{name}")
        lookup(create(), discrete)


if __name__ == "__main__":
    try:
        main()
    except (EOFError, KeyboardInterrupt):
        print("\nĐã thoát.")
