"""Giao diện máy tính tra cứu phân phối. Chạy: python tra_cuu_phan_phoi_gui.py."""

import tkinter as tk
from math import isfinite
from tkinter import ttk

from tra_cuu_phan_phoi import (
    DISTRIBUTIONS, FiniteUniform, interval_probability, quantile_rows, stats, tail_cutoff,
)


# Mỗi trường gồm nhãn, giá trị mặc định và loại dữ liệu.
PARAMETERS = {
    "1": (("Các giá trị (cách nhau bằng ;)", "", "list"),),
    "2": (("Xác suất thành công p", "0.5", "probability"),),
    "3": (("Số phép thử n", "", "count"), ("Xác suất thành công p", "0.5", "probability")),
    "4": (("Kích thước tổng thể N", "", "size"), ("Số thành công K", "", "count"),
          ("Số lượt rút n", "", "count")),
    "5": (("Số sự kiện kỳ vọng λ", "", "nonnegative"),),
    "6": (("Cận dưới a", "0", "real"), ("Cận trên b", "1", "real")),
    "7": (("Trung bình μ", "0", "real"), ("Độ lệch chuẩn σ", "1", "positive")),
    "8": (("Tốc độ λ", "", "positive"),),
    "9": (("Bậc tự do df", "", "positive"),),
    "10": (("Bậc tự do df", "", "positive"),),
    "11": (("Bậc tự do tử số df₁", "", "positive"), ("Bậc tự do mẫu số df₂", "", "positive")),
}

X_FIELD = (("Giá trị x", "", "real"),)
COMMON_OPERATIONS = {
    "P(X ≤ x)  ·  Đuôi trái": ("left", X_FIELD),
    "P(X ≥ x)  ·  Đuôi phải": ("right", X_FIELD),
    "P(a ≤ X ≤ b)  ·  Xác suất trong khoảng": (
        "interval", (("Cận dưới a", "", "real"), ("Cận trên b", "", "real"))),
    "Phân vị theo xác suất tích lũy p": ("quantile", (("Xác suất tích lũy p", "0.975", "level"),)),
    "Bảng phân vị và giá trị tới hạn": ("table", ()),
}
DISCRETE_OPERATIONS = {
    "P(X = x)  ·  Xác suất tại một điểm": ("point", X_FIELD),
    "P(X > x)  ·  Đuôi phải, bỏ x": ("strict_right", X_FIELD),
    "P(X < x)  ·  Đuôi trái, bỏ x": ("strict_left", X_FIELD),
}
CONTINUOUS_OPERATIONS = {
    "Mật độ f(x)": ("density", X_FIELD),
    "p-value hai phía  ·  Hai đuôi bằng nhau": ("two_tail", X_FIELD),
}

BACKGROUND = "#E8EFEC"
PAPER = "#FFFFFF"
INK = "#143832"
MUTED = "#526962"
SCREEN = "#113E35"
SCREEN_TEXT = "#D8F6BC"
ACCENT = "#236A51"
LINE = "#B6C9C0"


def parse_field(raw, label, kind):
    try:
        if kind == "list":
            values = [float(item.strip().replace(",", ".")) for item in raw.split(";")]
            if len(set(values)) == len(values) and all(map(isfinite, values)):
                return values
        elif kind in ("count", "size"):
            value = int(raw)
            if value >= (1 if kind == "size" else 0):
                return value
        else:
            value = float(raw.replace(",", "."))
            valid = {
                "real": True, "positive": value > 0, "nonnegative": value >= 0,
                "probability": 0 <= value <= 1, "level": 0 < value < 1,
            }
            if isfinite(value) and valid[kind]:
                return value
    except ValueError:
        pass

    requirement = {
        "list": "nhập các số phân biệt, cách nhau bằng dấu ;",
        "count": "nhập số nguyên không âm", "size": "nhập số nguyên dương",
        "real": "nhập một số hữu hạn", "positive": "nhập số lớn hơn 0",
        "nonnegative": "nhập số không âm", "probability": "nhập số từ 0 đến 1",
        "level": "nhập số lớn hơn 0 và nhỏ hơn 1",
    }
    raise ValueError(f"{label} cần giá trị hợp lệ ({requirement[kind]}).")


def make_distribution(key, params):
    if key == "4" and (params[1] > params[0] or params[2] > params[0]):
        raise ValueError("K và n phải nhỏ hơn hoặc bằng N.")
    if key == "6":
        a, b = params
        if b <= a or not isfinite(b - a):
            raise ValueError("Cận trên b phải lớn hơn a và b − a phải hữu hạn.")
        return stats.uniform(loc=a, scale=b - a)
    if key == "8":
        scale = 1 / params[0]
        if not isfinite(scale):
            raise ValueError("Tốc độ λ quá nhỏ để tính được 1/λ.")
        return stats.expon(scale=scale)

    factories = {
        "1": FiniteUniform, "2": stats.bernoulli, "3": stats.binom, "4": stats.hypergeom,
        "5": stats.poisson, "7": stats.norm, "9": stats.t, "10": stats.chi2, "11": stats.f,
    }
    return factories[key](*params)


def evaluate(dist, discrete, operation, args):
    if operation == "interval":
        low, high = args
        if high < low:
            raise ValueError("Cận trên b phải lớn hơn hoặc bằng a.")
        return interval_probability(dist, low, high, discrete)

    x = args[0]
    if operation in ("left", "right", "strict_left", "strict_right"):
        include_x = operation in ("left", "right")
        right_tail = operation.endswith("right")
        cutoff = tail_cutoff(dist, x, discrete, exclude=(include_x == right_tail))
        return dist.sf(cutoff) if right_tail else dist.cdf(cutoff)
    if operation == "two_tail":
        return min(1.0, 2 * min(dist.cdf(x), dist.sf(x)))
    method = {"point": "pmf", "density": "pdf", "quantile": "ppf"}[operation]
    return getattr(dist, method)(x)


class Calculator:
    def __init__(self, root):
        self.root = root
        self.root.title("Tra cứu phân phối · Xác suất Thống kê")
        self.root.geometry("900x690")
        self.root.minsize(750, 660)
        self.root.configure(bg=BACKGROUND)
        self.active_entry = None
        self.copy_text = ""
        self.parameter_fields = []
        self.query_fields = []
        self.menu_names = {info[0]: key for key, info in DISTRIBUTIONS.items()}
        self.distribution = tk.StringVar(value=DISTRIBUTIONS["7"][0])
        self.operation = tk.StringVar()
        self.display = tk.StringVar(value="—")
        self.display_label = tk.StringVar(value="KẾT QUẢ")
        self.status = tk.StringVar()
        self.table_note = tk.StringVar()
        self.configure_styles()
        self.build()
        self.set_distribution()
        self.root.bind("<Return>", self.calculate)
        self.root.bind("<KP_Enter>", self.calculate)

    def configure_styles(self):
        style = ttk.Style(self.root)
        style.theme_use("clam")
        style.configure("TCombobox", padding=(8, 6), font=("Segoe UI", 11))
        style.map("TCombobox", fieldbackground=[("readonly", PAPER)],
                  foreground=[("readonly", INK)])
        style.configure("TEntry", padding=(8, 5), fieldbackground=PAPER, foreground=INK)
        style.configure("Treeview", background=PAPER, fieldbackground=PAPER,
                        foreground=INK, rowheight=25, font=("Segoe UI", 10))
        style.configure("Treeview.Heading", background=BACKGROUND, foreground=INK,
                        padding=(6, 4), font=("Segoe UI", 9, "bold"))
        style.configure("Key.TButton", padding=(4, 9), background=PAPER,
                        foreground=INK, font=("Segoe UI", 14, "bold"))
        style.map("Key.TButton", background=[("active", "#D0E3D8")])
        style.configure("Compute.TButton", padding=(7, 9), background=ACCENT,
                        foreground=PAPER, font=("Segoe UI", 14, "bold"))
        style.map("Compute.TButton", background=[("active", "#18513E")])

    def build(self):
        header = tk.Frame(self.root, bg=SCREEN, padx=24, pady=14)
        header.pack(fill="x")
        tk.Label(header, text="Tra cứu phân phối", bg=SCREEN, fg=PAPER,
                 font=("Segoe UI", 23, "bold")).pack(side="left")
        tk.Label(header, text="XÁC SUẤT THỐNG KÊ", bg=SCREEN, fg=SCREEN_TEXT,
                 font=("Segoe UI", 9, "bold")).pack(side="right")

        body = tk.Frame(self.root, bg=BACKGROUND)
        body.pack(fill="both", expand=True, padx=20, pady=18)
        body.columnconfigure(0, weight=3, minsize=390)
        body.columnconfigure(1, weight=2, minsize=275)
        body.rowconfigure(0, weight=1)

        form = tk.Frame(body, bg=PAPER, padx=16, pady=13, highlightbackground=LINE,
                        highlightthickness=1)
        form.grid(row=0, column=0, sticky="nsew", padx=(0, 14))
        self.label(form, "Phân phối", bold=True).pack(anchor="w")
        distribution_box = ttk.Combobox(form, textvariable=self.distribution,
                                         values=list(self.menu_names), state="readonly",
                                         font=("Segoe UI", 11))
        distribution_box.pack(fill="x", pady=(3, 9))
        distribution_box.bind("<<ComboboxSelected>>", self.set_distribution)
        self.parameter_area = tk.Frame(form, bg=PAPER)
        self.parameter_area.pack(fill="x", pady=(0, 8))

        self.label(form, "Phép tra", bold=True).pack(anchor="w")
        self.operation_box = ttk.Combobox(form, textvariable=self.operation,
                                          state="readonly", font=("Segoe UI", 11))
        self.operation_box.pack(fill="x", pady=(3, 8))
        self.operation_box.bind("<<ComboboxSelected>>", self.set_operation)
        self.query_area = tk.Frame(form, bg=PAPER)
        self.query_area.pack(fill="x", pady=(0, 7))

        self.error_label = self.label(form, variable=self.status, wrap=330)
        self.error_label.pack(anchor="w", pady=(6, 0))
        self.table_area = tk.Frame(form, bg=PAPER)
        self.table = ttk.Treeview(self.table_area, columns=("level", "left", "right"),
                                  show="headings", height=7)
        for column in self.table["columns"]:
            self.table.column(column, width=90, minwidth=45, anchor="center")
        self.label(self.table_area, variable=self.table_note, muted=True, wrap=330).pack(anchor="w")
        self.table.pack(fill="x", pady=(4, 0))
        self.set_table_headers(("Mức xác suất", "Ngưỡng trái", "Ngưỡng phải"))

        calculator = tk.Frame(body, bg=BACKGROUND)
        calculator.grid(row=0, column=1, sticky="nsew")
        screen = tk.Frame(calculator, bg=SCREEN, padx=14, pady=12)
        screen.pack(fill="x", pady=(0, 10))
        tk.Label(screen, textvariable=self.display_label, bg=SCREEN, fg="#BCE0CB",
                 font=("Segoe UI", 10), anchor="w").pack(fill="x")
        tk.Label(screen, textvariable=self.display, bg=SCREEN, fg=SCREEN_TEXT,
                 font=("Consolas", 28, "bold"), anchor="e").pack(fill="x", pady=(3, 0))

        keypad = tk.Frame(calculator, bg=BACKGROUND)
        keypad.pack(fill="x")
        for col in range(4):
            keypad.columnconfigure(col, weight=1, uniform="key")
        rows = (("7", "8", "9", "⌫"), ("4", "5", "6", "C"),
                ("1", "2", "3", "−"), ("0", ".", ";", "E"))
        for row, keys in enumerate(rows):
            for col, key in enumerate(keys):
                ttk.Button(keypad, text=key, style="Key.TButton",
                           command=lambda key=key: self.press(key), takefocus=False).grid(
                    row=row, column=col, sticky="ew", padx=3, pady=3)
        ttk.Button(keypad, text="=  Tính", style="Compute.TButton",
                   command=self.calculate).grid(
            row=4, column=0, columnspan=4, sticky="ew", padx=3, pady=(5, 3))
        ttk.Button(calculator, text="Sao chép kết quả", command=self.copy_result).pack(
            fill="x", padx=3, pady=(9, 0))

    @staticmethod
    def label(parent, text="", *, variable=None, bold=False, muted=False, wrap=0):
        return tk.Label(parent, text=text, textvariable=variable, bg=PAPER,
                        fg=MUTED if muted else INK, anchor="w", justify="left",
                        wraplength=wrap, font=("Segoe UI", 10, "bold" if bold else "normal"))

    def set_table_headers(self, labels):
        for column, label in zip(self.table["columns"], labels):
            self.table.heading(column, text=label)

    def fields(self, parent, specs, previous=None):
        for child in parent.winfo_children():
            child.destroy()
        fields = []
        parent.columnconfigure(1, weight=1)
        for row, (label, default, kind) in enumerate(specs):
            self.label(parent, label).grid(row=row, column=0, sticky="w", padx=(0, 10), pady=2)
            initial = previous.get((label, kind), default) if previous else default
            value = tk.StringVar(value=initial)
            entry = ttk.Entry(parent, textvariable=value, font=("Segoe UI", 11), width=10)
            entry.value = value
            entry.grid(row=row, column=1, sticky="ew", pady=2)
            entry.bind("<FocusIn>", lambda event: self.remember_entry(event.widget))
            value.trace_add("write", self.input_changed)
            fields.append((entry, label, kind))
        return fields

    def input_changed(self, *_args):
        if self.copy_text or self.status.get():
            self.reset_output()

    def remember_entry(self, entry):
        self.active_entry = entry

    def set_distribution(self, _event=None):
        key = self.menu_names[self.distribution.get()]
        _, self.discrete, _ = DISTRIBUTIONS[key]
        self.distribution_key = key
        self.parameter_fields = self.fields(self.parameter_area, PARAMETERS[key])
        extra = DISCRETE_OPERATIONS if self.discrete else CONTINUOUS_OPERATIONS
        self.operations = {**COMMON_OPERATIONS, **extra}
        self.operation_box.configure(values=list(self.operations))
        if self.operation.get() not in self.operations:
            self.operation.set(next(iter(self.operations)))
        self.set_operation(focus_parameter=True)

    def set_operation(self, _event=None, *, focus_parameter=False):
        self.operation_key, specs = self.operations[self.operation.get()]
        previous = {(label, kind): entry.get() for entry, label, kind in self.query_fields}
        self.query_fields = self.fields(self.query_area, specs, previous)
        first = self.parameter_fields if focus_parameter or not specs else self.query_fields
        self.active_entry = first[0][0]
        self.active_entry.focus_set()
        self.active_entry.selection_range(0, tk.END)
        self.reset_output()

    def reset_output(self):
        self.table.delete(*self.table.get_children())
        self.table_area.pack_forget()
        self.display.set("—")
        self.display_label.set("KẾT QUẢ")
        self.copy_text = ""
        self.status.set("")

    def press(self, key):
        entry = self.active_entry
        entry.focus_set()
        if key == "C":
            entry.delete(0, tk.END)
            self.reset_output()
            return
        if entry.selection_present():
            entry.delete("sel.first", "sel.last")
        elif key == "⌫":
            cursor = entry.index(tk.INSERT)
            if cursor > 0:
                entry.delete(cursor - 1, cursor)
        if key != "⌫":
            entry.insert(tk.INSERT, "-" if key == "−" else key)

    @staticmethod
    def values(fields):
        return [parse_field(entry.get().strip(), label, kind) for entry, label, kind in fields]

    def calculate(self, _event=None):
        self.reset_output()
        try:
            dist = make_distribution(self.distribution_key, self.values(self.parameter_fields))
            if self.operation_key == "table":
                self.show_table(dist)
            else:
                args = self.values(self.query_fields)
                value = float(evaluate(dist, self.discrete, self.operation_key, args))
                if value != value:
                    raise ValueError("Không tính được kết quả với các tham số này.")
                self.copy_text = f"{value:.12g}"
                self.display.set(f"{value:.10g}")
                self.display_label.set(self.operation.get().split("  ·")[0])
        except (ValueError, OverflowError, ZeroDivisionError) as error:
            self.error_label.configure(fg="#A1392B")
            self.status.set(str(error))
        return "break"

    def show_table(self, dist):
        if self.discrete:
            labels = ("p tích lũy", "Phân vị q", "P(X > q)")
            self.table_note.set("q nhỏ nhất sao cho P(X ≤ q) ≥ p.")
        else:
            labels = ("α mỗi đuôi", "Ngưỡng trái", "Ngưỡng phải")
            self.table_note.set("Ngưỡng trái và phải có xác suất α ở đuôi tương ứng.")
        self.set_table_headers(labels)
        tsv = ["\t".join(labels)]
        for index, (level, left, right) in enumerate(quantile_rows(dist, self.discrete)):
            values = (f"{level:.3f}", f"{left:.10g}", f"{right:.10g}")
            self.table.insert("", "end", values=values, tags=("even" if index % 2 == 0 else "odd",))
            tsv.append("\t".join(values))
        self.table.tag_configure("even", background="#EFF6F1")
        self.table_area.pack(fill="x")
        self.copy_text = "\n".join(tsv)
        self.display.set(f"{len(tsv) - 1} mức")
        self.display_label.set("BẢNG PHÂN VỊ")

    def copy_result(self):
        if self.copy_text:
            self.root.clipboard_clear()
            self.root.clipboard_append(self.copy_text)
            self.error_label.configure(fg=MUTED)
            self.status.set("Đã sao chép.")


def main():
    root = tk.Tk()
    Calculator(root)
    root.mainloop()


if __name__ == "__main__":
    main()
