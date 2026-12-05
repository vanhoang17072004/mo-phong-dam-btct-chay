# Mô phỏng dầm bê tông cốt thép chịu cháy theo chiều dày lớp bảo vệ

Mã nguồn kèm Đồ án tốt nghiệp của Nguyễn Văn Hoàng (GVHD: ThS. Ngô Đình Đạt).
Nội dung kho tương ứng với Phụ lục A và Phụ lục B của đồ án.

## Nội dung kho

| File | Dùng để | Môi trường |
|---|---|---|
| `abaqus_mo_phong_dam_chay.py` | Tạo mô hình (10 bước của mục 2.4), chạy 52 Job của Chương 3 và mục 2.7, đọc kết quả từ file .odb | Abaqus/CAE 2017 (Python 2.7) |
| `loi_giai_sai_phan.py` | Lời giải sai phân hữu hạn 2D (Phụ lục B) để kiểm tra số học mô hình Abaqus | Python 3, NumPy |
| `iso834_amplitude.txt` | Đường cong ISO 834, 281 điểm (t giây, nhiệt độ °C) | Nhập vào Amplitude |
| `betong_he_so_dan_nhiet.txt` | Hệ số dẫn nhiệt bê tông, giới hạn dưới BT2 (λ mW/mm·K = W/m·K, nhiệt độ °C) | Nhập vào Material |
| `betong_nhiet_dung_rieng.txt` | Nhiệt dung riêng bê tông, độ ẩm 1,5 % (c mJ/tonne·K, nhiệt độ °C) | Nhập vào Material |

Ba file `.txt` có hai cột, cách nhau bằng dấu phẩy, dán thẳng được vào bảng nhập liệu của Abaqus.
Script Abaqus cũng tự ghi lại ba file này vào Work Directory mỗi lần chạy.

Hệ đơn vị trong Abaqus: tonne – mm – s – °C (Bảng 2.2 của đồ án).

## Chạy mô hình Abaqus

1. Chép `abaqus_mo_phong_dam_chay.py` vào Work Directory của Abaqus/CAE 2017.
2. Mở file, sửa hai dòng đầu nếu cần:
   - `CHAY_THU = True` chỉ chạy một Job (`KB1_BT2_c20_luoi5`) để thử;
   - `BO_QUA_JOB_DA_CO = True` bỏ qua Job đã có file .odb chạy xong, chỉ đọc lại kết quả.
3. Trong Abaqus/CAE chọn **File → Run Script…** và chọn file.
4. Kết quả của mọi Job được ghi vào `ket_qua_tong_hop.csv` (cột: job, điểm đọc, T30, T60, T90, T120).
   Job bị lỗi được in ra cuối để chạy lại riêng.

Danh sách 52 Job nằm trong hàm `danh_sach()` và trùng với Bảng A.1 của đồ án:

| Nhóm | Job | Số Job |
|---|---|---|
| Hội tụ lưới (KB1, BT2, c = 20 mm) | `KB1_BT2_c20_luoi10`, `_luoi5`, `_luoi2_5` | 3 |
| Bước thời gian lớn nhất 2 s | `KB1_BT2_c20_dt2` | 1 |
| Mô hình gốc BT2, c = 50 và 70 mm | `KB1_BT2_c50`, `KB1_BT2_c70` | 2 |
| Giới hạn trên BT1 | `KB1_BT1_c20`, `_c50`, `_c70` | 3 |
| Độ ẩm 0 % và 3 % (BT3, BT4) | `KB1_BT3_c…`, `KB1_BT4_c…` | 6 |
| Cháy mặt đáy, ba phương án kích thước (BT1) | `KB1_BT1_PA1_c…`, `_PA2_c…`, `_PA3_c…` | 9 |
| Cháy ba mặt, bốn kích thước (BT2) | `KB2_BT2_goc_c…`, `_PA1_c…`, `_PA2_c…`, `_PA3_c…` | 12 |
| Đường kính φ12, φ14 (BT2 và BT1) | `KB1_BT2_phi12_c…`, …, `KB1_BT1_phi14_c…` | 12 |
| Mô hình có vùng thép (mục 2.7) | `KB1_BT2_cothep_c20/50/70`, `KB2_BT2_cothep_c20` | 4 |
| **Tổng** | | **52** |

## Chạy lời giải sai phân

```bash
pip install numpy
python3 loi_giai_sai_phan.py
```

Ví dụ trong khối `if __name__ == '__main__':` giải dầm 200 × 400 mm cháy mặt đáy (KB1), vật liệu BT2,
đọc nhiệt độ tại tâm thanh thép góc (a = 28 mm) ở 30, 60, 90, 120 phút.

Hàm chính:

```python
giai(B=0.200, H=0.400, kich_ban='KB1', vat_lieu='BT2', dx=0.002, dt=0.5,
     t_cuoi=7200.0, diem_doc={'ten': (x, y)}, moc_thoi_gian=(1800, 3600, 5400, 7200),
     rho20=2500.0, rho_thay_doi=False)
```

- `kich_ban`: `'KB1'` cháy mặt đáy, `'KB2'` cháy đáy và hai mặt bên.
- `vat_lieu`: `'BT1'`, `'BT2'`, `'BT3'`, `'BT4'` (như Bảng 3.11 của đồ án).
- `rho_thay_doi=True`: khối lượng riêng giảm theo nhiệt độ theo EN 1992-1-2 điều 3.3.2
  (dùng cho cột ρ(θ) của Bảng 3.4, với `rho20=2300`).
- Đơn vị SI (m, s, W, J, kg); điểm đọc phải nằm đúng trên nút lưới.
- Điều kiện ổn định của sơ đồ hiện xem Phụ lục B.5: với Δx = 2 mm, giữ Δt ≤ 0,8 s (mặc định 0,5 s).
