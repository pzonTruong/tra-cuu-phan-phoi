# Tra cứu phân phối

**[Tải TraCuuPhanPhoi.exe cho Windows 64-bit (v1.0.0)](https://github.com/pzonTruong/tra-cuu-phan-phoi/releases/download/v1.0.0/TraCuuPhanPhoi.exe)** · **[Tải bản Arch Linux x86_64 (v1.0.0)](https://github.com/pzonTruong/tra-cuu-phan-phoi/releases/download/v1.0.0/TraCuuPhanPhoi-arch-linux-x86_64.tar.gz)**

Trên Windows, nhấp đúp vào tệp `.exe`. Trên Arch Linux, giải nén gói `.tar.gz` rồi chạy `./TraCuuPhanPhoi`. Cả hai bản đều kèm Python và SciPy.

Máy tính xác suất bằng tiếng Việt dành cho môn Xác suất Thống kê. Ứng dụng có bàn phím số, tra xác suất đuôi, tính xác suất trong một khoảng và hiển thị bảng phân vị.

## Chạy từ mã nguồn

Dùng Python 3.12 với Tkinter. Cài thư viện và mở giao diện từ thư mục dự án:

```sh
python -m pip install -r requirements.txt
python tra_cuu_phan_phoi_gui.py
```

Chạy `python tra_cuu_phan_phoi.py` để dùng bản dòng lệnh.

## Cách tra

Chọn phân phối, nhập tham số, chọn phép tra rồi bấm **= Tính** hoặc nhấn **Enter**. Ví dụ, chọn Student t với 9 bậc tự do và tra đuôi phải tại `3.279649` để được p-value khoảng `0.00476731`. Chọn **Bảng phân vị và giá trị tới hạn** để xem ngưỡng ở các mức xác suất thường dùng.

- **Rời rạc:** đều rời rạc, Bernoulli, nhị thức, siêu bội và Poisson.
- **Liên tục:** đều, chuẩn, mũ, Student t, chi-bình phương và Fisher F.

## Đóng gói cho Windows

Trong môi trường Python đã cài các phụ thuộc, chạy:

```sh
python -m pip install pyinstaller
python -m PyInstaller --onefile --windowed --name TraCuuPhanPhoi tra_cuu_phan_phoi_gui.py
```

Tệp chạy nằm ở `dist/TraCuuPhanPhoi.exe`.
