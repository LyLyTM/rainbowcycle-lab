# rainbowcycle-lab

Census exact cho **tập độc lập rainbow** trên chu trình và đồ thị bậc tối đa
hai: họ có thứ tự gồm `k` tập độc lập cỡ `n`, hỏi có chọn được `m` đỉnh đôi
một không kề, mỗi đỉnh từ một chỉ số khác nhau hay không.

Cảm hứng từ abstract của Xinmin Hou & Tongchang Miao, *Rainbow Independent
Sets in Cycles and Graphs of Maximum Degree Two* (arXiv:2612.38967, nộp
23/12/2026, https://arxiv.org/abs/2612.38967). Chỉ đọc abstract: lab **không**
tái lập chứng minh của tác giả. Khẳng định của tác giả (chưa tái lập ở đây):
`f_{C_t}(n,n)=n` với `t>=2n+1`, và `f_{D(2)}(n,n-1)=n-1` cho đồ thị bậc tối
đa hai. Mô hình lab tự định nghĩa tường minh trong `rainbowcyclelab/core.py`:
đồ thị là mặt nạ kề bitmask, họ là tuple có thứ tự (lặp lại được) các tập độc
lập cỡ `n`, oracle rainbow là backtracking, census liệt kê họ theo đa tập rồi
nhân trọng số đa thức (exact vì tính chất rainbow bất biến hoán vị), mọi số
là số nguyên/`Fraction`, thư viện chuẩn thuần.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 19 test
python3 -m benchmarks.bench                # 9 bảng census, ~20 giây
```

## Phát hiện (census exact, phạm vi ghi rõ)

- **Ngưỡng `t=2n+1` sắc**: tại `t=2n` chỉ có đúng hai tập độc lập cỡ `n`
  (chẵn/lẻ), và chỉ đúng 2 họ hằng (toàn chẵn hoặc toàn lẻ) trong `2^n` họ có
  rainbow cỡ `n` — tỉ lệ `1/2^(n-1)` (`n=2..6`); họ trộn có rainbow tối đa
  `n-1`. Từ `t=2n+1` trở đi tỉ lệ là 1 trong mọi census đã chạy, kể cả
  `n=7, t=15` (170.859.375 họ) và `n=5, t=12` (60.466.176 họ).
- **Bậc hai là biên thật**: census mọi loại đồ thị bậc ≤2 (hợp rời đường đi/
  chu trình) tới 8 đỉnh với `n=3` (49.756 họ) và tới 7 đỉnh với `n=4`
  (82.939 họ): `k=n-1` tập cỡ `n` luôn có rainbow `n-1`, 0 ngoại lệ. Nhưng
  bậc ba đã vỡ: trong `K_{3,3}` hai phía là tập độc lập cỡ 3 mà mọi cặp chéo
  đều kề, họ trộn không có nổi rainbow cỡ 2; tỉ lệ họ tốt của `K_{n,n}` là
  `1/2^(n-2)` (`n=3,4,5`: 1/2, 1/4, 1/8). Transversal bỏ điều kiện kề thì
  vẫn đầy đủ trong ví dụ đó (2 so với rainbow 1) — điều kiện không kề chịu
  lực, không phải Hall.
- **Đa dạng làm nghèo rainbow**: trên `C_{2n+1}` với `k=m=n`, số assignment
  rainbow trung bình là `162/49` (`n=3`), `2048/243` (`n=4`),
  `375000/14641` (`n=5`); tối thiểu là 1, 2, 3 tương ứng. Nhóm theo số tập
  phân biệt trong họ, trung bình giảm đơn điệu: họ hằng đạt `n!` assignment
  (24 khi `n=4`, 120 khi `n=5`), họ toàn tập phân biệt chỉ còn `45/7`
  (`n=4`) và `123/7` (`n=5`). Số tập đỉnh rainbow phân biệt trung bình là
  `13/7`, `7/3`, `31/11`.
- **Greedy hụt dù oracle bảo đảm**: trên `C_9, n=4` (mọi họ đều có rainbow 4),
  greedy nhãn nhỏ nhất chỉ thành công `1889/6561` (~28,8%), most-constrained
  `3107/6561` (~47,4%), ngược thứ tự `1207/2187` (~55,2%), least-blocking tốt
  nhất `1939/2187` (~88,7%) nhưng vẫn hụt; trên `C_11, n=5` nhãn nhỏ nhất
  sụp còn ~15,2%. Không chiến lược greedy nào trong bốn chiến lược đạt bảo
  đảm ở `n=3,4,5`.
- **Cấu trúc khe**: tập độc lập cỡ `n` trên `C_{2n+1}` có đúng `2n+1` tập, tất
  cả cùng kiểu khe `(1,...,1,2)`; `t=2n+2` tách thành hai kiểu khe (ví dụ
  `n=4`: `(1,1,1,3)` ×10 và `(1,1,2,2)` ×15).
- **Hai phép quay**: họ gồm `a` bản của `A` và `n-a` bản của `rot(A,d)` trên
  `C_{2n+1}` có số assignment chỉ phụ thuộc `|A ∩ rot(A,d)|` trong census
  `n=4,5`: giao nhau `n-1` (quay ±2) vẫn đủ `n!` như họ hằng, giao nhau 0
  (quay ±1) nghèo nhất (họ cân bằng `a=2, n=4` chỉ 4 assignment so với 24).

## Giới hạn

Census họ phình theo số tập độc lập: `t` lớn hơn `2n+2` với `n>=6` chưa chạy
trọn (số đa tập họ quá lớn); đồ thị bậc ≤2 mới tới 8 đỉnh; greedy mới bốn
chiến lược tự định nghĩa. Đây là kiểm chứng trên dữ liệu nhỏ, không phải
chứng minh.

## English summary

Exact censuses of rainbow independent sets on cycles and max-degree-two
graphs (stdlib-only Python, integer/Fraction arithmetic). The `t=2n+1` cycle
threshold is sharp in census (at `t=2n` only the two constant families work);
max degree two is a real boundary (`K_{3,3}` already fails); family diversity
monotonically reduces the mean number of rainbow assignments; and four greedy
strategies all fall short of the oracle guarantee. Inspired by the abstract of
arXiv:2612.38967; the authors' proofs are not reproduced.

MIT License.
