# affinepart-lab

Census exact cho **phân hoạch affine** của không gian vector hữu hạn
`F_q^n`: phủ rời toàn bộ điểm bằng các không gian con affine khác rỗng
`b_i + L_i`, không nhất thiết cùng chiều.

Cảm hứng từ abstract của Yuriy Tarannikov, *Extremal affine partitions of
finite vector spaces: a sharp dimension bound, classification, and
asymptotic enumeration* (arXiv:2612.39061, nộp 23/12/2026,
https://arxiv.org/abs/2612.39061). Chỉ đọc abstract: lab **không** tái lập
chứng minh phân loại hay công thức tiệm cận của tác giả. Khẳng định của tác
giả (chưa tái lập ở đây): bất đẳng thức sắc
`(q-1)(dim V - dim giao L_i) <= s-1`; khối xây dựng đẳng thức duy nhất là
`q` điểm của `F_q`, riêng `q=2` thêm phân hoạch `F_2^3` thành bốn đường
thẳng hướng đôi một khác nhau; chiều tối đa cho phân hoạch đồng nhất đối
chiều `m` giao hướng bằng 0 là `N_q(m) = (q^m-1)/(q-1)`; và
`c_q(n,m) ~ C_q(m) q^{N_q(m) n}` với `C_2(2) = 7/12`, `C_2(3) = 61/9216`.
Mô hình lab tự định nghĩa tường minh trong `affinepartlab/core.py`: điểm là
tuple trên `range(q)`, tập điểm là bitmask, không gian con liệt kê bằng bao
đóng span, census là DP exact-cover trên mask còn lại với trạng thái phụ là
giao các hướng đã chọn (phân phối chung của số khối `s`, hồ sơ chiều,
`dim giao L_i`), mọi số nguyên/`Fraction`, thư viện chuẩn thuần. Slack của
một phân hoạch là `s-1-(q-1)(n-dim giao L_i)`; đẳng thức khi slack bằng 0.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 21 test
python3 -m benchmarks.bench                # 10 bảng census, ~30 giây
```

## Phát hiện (census exact, phạm vi ghi rõ)

- **Bất đẳng thức không vi phạm ở đâu và đẳng thức hiếm dần**: census trọn
  `F_2^2` (11 phân hoạch), `F_2^3` (912), `F_2^4` (68.002.787), `F_3^2`
  (30), `F_3^3` (7.761.028): slack tối thiểu luôn 0, nhưng tỉ lệ đẳng thức
  tụt từ 25,4% (`F_2^3`) xuống 0,0297% (`F_2^4`) và 0,0143% (`F_3^3`);
  slack trung bình 1,04 / 4,34 / 8,49 tương ứng. Với `q=3` slack luôn chẵn
  (khối có kích thước lẻ nên `s` lẻ).
- **Kiểu đẳng thức ít và cứng**: `F_2^3` chỉ có 5 kiểu (1; 2 mặt phẳng
  song song ×7; 2 đường thẳng + 1 mặt phẳng ×42; 4 đường thẳng ×98;
  2 điểm + đường thẳng + mặt phẳng ×84). `F_3^3` đẳng thức `s=7`,
  giao hướng 0, đúng hai hồ sơ `(0,6,1)` và `(3,2,2)`, mỗi hồ sơ 468
  phân hoạch. Số khối tối thiểu với giao hướng 0 là `n+1` khi `q=2`
  (`n=3,4`) và `2n+1` khi `q=3` (`n=2,3`), đúng biên đẳng thức.
- **Khối xây dựng thêm của `q=2` đếm được**: 105 phân hoạch `F_2^3` thành
  4 đường thẳng tách thành 56 hướng đôi một khác nhau (khối xây dựng của
  tác giả), 42 kiểu lặp hướng `2+2` (thế fractal), 7 song song hết.
  Chỉ 98 phân hoạch đầu đạt đẳng thức.
- **Tỉ lệ `c_q(n,m)/q^{N_q(m)n}` tiến về hằng số của tác giả từ dưới
  (trừ một trường hợp vượt)**: `c_2(n,2)` với `n=2..6` là
  1, 105, 1505, 15345, 137361, tỉ lệ 0,0156 → 0,2051 → 0,3674 → 0,4683 →
  0,5240 so giới hạn `7/12 ≈ 0,5833`. Nhưng `c_2(4,3) = 2.027.025` cho tỉ
  lệ 0,007551, đã **vượt** `C_2(3) = 61/9216 ≈ 0,006619` ở `n=4` — hội tụ
  không đơn điệu từ dưới. `c_3(n,1) = (3^n-1)/2` exact ở `n=1..4` (chỉ lớp
  song song của một siêu phẳng), tỉ lệ tiến về `1/2`; `c_3(3,2) = 17641`,
  tỉ lệ 0,0332.
- **Giao hướng của phân hoạch đồng nhất chỉ nhận hai giá trị trong
  census**: `dim giao` luôn thuộc `{max(0, n-N_q(m)), max(0, n-N_q(m))+1}`
  ở mọi trường hợp đã chạy — ví dụ `q=2, m=2`: `n=3` cho {0: 98, 1: 7},
  `n=4` cho {1: 1470, 2: 35}, `n=5` cho {2: 15190, 3: 155}; giá trị lớn
  hơn đúng là các lớp song song. Biên `n = N_q(m)` sắc: vượt qua nó giao
  hướng bị ép dương.
- **Xây dựng fractal đệ quy kiểm chứng trực tiếp**: thế tọa độ
  `(t, y_0, ..., y_{q-1})` cho phân hoạch đối chiều `m` của `F_q^{N_q(m)}`
  giao hướng 0, slack 0, kiểm chứng bằng hạng Gauss cho `(q,m)` =
  (2,2), (2,3), (3,1), (3,2) — gồm `F_2^7` thành 8 khối chiều 4 và
  `F_3^4` thành 9 mặt phẳng.
- **Quá trình gộp nhận diện khối xây dựng**: từ phân hoạch điểm đơn, gộp
  hai khối khi hợp là không gian affine thực sự. Trên `F_2^3` (6.384 dãy
  gộp tối đa, exact) trạng thái kết thúc chỉ gồm 56 phân hoạch bốn đường
  thẳng hướng phân biệt và 7 phân hoạch hai mặt phẳng song song — mọi
  trạng thái kết thúc đều đẳng thức, và kiểu fractal `2+2` không bao giờ
  là điểm dừng vì hai đường thẳng song song còn gộp tiếp được; 78,9% dãy
  kết thúc ở 2 khối. Trên `F_3^2` quá trình kẹt ngay từ đầu (hợp hai điểm
  không phải đường thẳng `F_3`). Gộp ngẫu nhiên trên `F_2^4` (500 lần,
  seed cố định) thường dừng ở `s=6` hoặc `7`, chỉ 9/500 lần về được
  `s=2`.

## Giới hạn

Census trọn mới tới `F_2^4` và `F_3^3`; `c_2(5,3)` và `c_2(7,2)` vượt
tầm DP mask hiện tại (chưa chạy xong trong vài phút) nên tỉ lệ tiệm cận
mới có ít điểm; quá trình gộp exact mới tới `F_2^3`. Đây là kiểm chứng
trên dữ liệu nhỏ, không phải chứng minh.

## English summary

Exact censuses of affine partitions of `F_q^n` (stdlib-only Python,
integer/Fraction arithmetic, exact-cover DP over point masks with the
running direction intersection as state). The sharp inequality
`(q-1)(n - dim intersection of directions) <= s-1` holds with equality
fractions dropping from 25.4% (`F_2^3`) to 0.03% (`F_2^4`); the 105
four-line partitions of `F_2^3` split into 56 pairwise-distinct-direction
(the author's extra binary building block), 42 fractal `2+2`, and 7
parallel; `c_2(n,2)/2^{3n}` climbs 0.016 to 0.524 toward the author's
`7/12` while `c_2(4,3)` already overshoots `61/9216`; `c_3(n,1) =
(3^n-1)/2` exactly in census; homogeneous direction intersections take
only the two values `max(0, n-N_q(m))` and one more; a recursive fractal
construction attains equality at `n = N_q(m)`; and maximal merge sequences
from singletons on `F_2^3` terminate exactly at the 56 distinct-direction
partitions plus 7 parallel-plane splits. Inspired by the abstract of
arXiv:2612.39061; the author's proofs are not reproduced.

MIT License.
