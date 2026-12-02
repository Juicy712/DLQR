"""Create an offline, data-driven visual overview for human review."""

import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def main():
    with (ROOT / "results" / "weight_metrics.csv").open(encoding="utf-8-sig", newline="") as file:
        rows = list(csv.DictReader(file))
    with (ROOT / "results" / "model_summary.json").open(encoding="utf-8") as file:
        model = json.load(file)
    with (ROOT / "results" / "sampling_nonlinear_metrics.csv").open(
        encoding="utf-8-sig", newline=""
    ) as file:
        sampling = {(int(row["sampling_ms"]), row["method"]): row
                    for row in csv.DictReader(file)}
    c80, d80 = (sampling[(80, key)] for key in ["continuous", "discrete"])
    by_case = {(row["weight"], int(row["initial_angle_deg"])): row for row in rows}
    low, base, high = (by_case[(key, 10)] for key in ["low", "base", "high"])
    displacement_drop = (1 - float(high["max_cart_m"])/float(low["max_cart_m"])) * 100
    force_rise = (float(high["peak_force_N"])/float(low["peak_force_N"]) - 1) * 100
    labels = {"low": "低", "base": "基准", "high": "高"}
    table = []
    for angle in [5, 10, 15]:
        for key in ["low", "base", "high"]:
            row = by_case[(key, angle)]
            table.append(
                f"<tr><td>{angle}°</td><td>{labels[key]}（{float(row['q_phi']):.0f}）</td>"
                f"<td>{float(row['settling_s']):.2f} s</td>"
                f"<td>{float(row['cart_settling_s']):.2f} s</td>"
                f"<td>{float(row['max_cart_m']):.3f} m</td>"
                f"<td>{float(row['peak_force_N']):.2f} N</td>"
                f"<td>{float(row['rms_force_N']):.2f} N</td></tr>"
            )
    critical_ms = model["emulated_linear_critical_sampling_s"] * 1000
    content = f"""<!doctype html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>倒立摆 DLQR 仿真结果阅览</title>
<style>
* {{box-sizing:border-box}}
body {{margin:0; background:#eef3f5; color:#263847; font:16px/1.8 "Microsoft YaHei","Noto Sans CJK SC",sans-serif}}
main {{max-width:1120px; margin:36px auto; background:#fff; box-shadow:0 12px 45px #17334a14}}
header {{padding:60px 68px 50px; background:linear-gradient(135deg,#173b51,#215b70); color:#fff}}
.eyebrow {{font-size:13px; letter-spacing:.16em; color:#a2d7dc}}
h1 {{font-size:34px; letter-spacing:.02em; line-height:1.35; margin:12px 0}}
header p {{color:#d5e6e9; margin:8px 0; max-width:780px}}
.body {{padding:30px 68px 65px}}
section {{margin-top:48px}}
h2 {{font-size:24px; color:#173b51; margin:0 0 12px; border-left:5px solid #278397; padding-left:14px}}
h3 {{font-size:17px; color:#21475a; margin:22px 0 6px}}
p {{margin:9px 0 14px}}
.links {{display:flex; flex-wrap:wrap; gap:10px 22px; margin-top:20px; font-size:14px}}
.links a {{color:#c0eff1; text-decoration:underline; text-underline-offset:4px}}
.cards {{display:grid; grid-template-columns:repeat(3,1fr); gap:16px; margin:22px 0}}
.card {{background:#f3f8f8; border:1px solid #dcebed; padding:18px 20px; border-radius:8px}}
.number {{font-size:27px; font-weight:700; color:#1c7285; line-height:1.2}}
.note {{font-size:13px; color:#647a87; margin-top:5px}}
figure {{margin:23px 0 32px}}
img {{display:block; max-width:100%; height:auto; margin:auto}}
figcaption {{text-align:center; color:#687e89; font-size:13px; margin-top:8px}}
table {{border-collapse:collapse; width:100%; font-size:14px}}
.table-scroll {{overflow-x:auto}}
th,td {{border-bottom:1px solid #dce6ea; text-align:right; padding:9px 8px}}
th {{background:#f2f7f8; color:#355262}}
th:first-child,td:first-child,th:nth-child(2),td:nth-child(2) {{text-align:left}}
.callout {{border-left:4px solid #278397; background:#f3f8f8; padding:12px 18px; margin:18px 0}}
a {{color:#147b92; text-decoration:none}}
a:hover {{text-decoration:underline}}
footer {{color:#6a7f8b; border-top:1px solid #dce6ea; margin-top:46px; padding-top:20px; font-size:13px}}
@media(max-width:700px) {{
  main {{margin:0}} header {{padding:35px 23px}} .body {{padding:20px 23px 45px}}
  h1 {{font-size:27px}} .cards {{grid-template-columns:1fr}} table {{font-size:12px}}
  table {{min-width:500px}} th,td {{padding:7px 4px}}
}}
@media print {{
  body {{background:white}} main {{margin:0; box-shadow:none}}
  header {{background:white; color:#173b51; padding:24px 0}}
  header p,.eyebrow,.links a {{color:#355262}}
  .body {{padding:0}} figure,table,.cards {{break-inside:avoid}}
}}
</style>
</head>
<body><main>
<header>
<div class="eyebrow">最优控制与状态估计 · 小组仿真</div>
<h1>小车倒立摆<br>离散 LQR 平衡控制</h1>
<p>从倒立摆建模出发，比较角度权重、初始倾角和采样周期对闭环响应的影响。</p>
<nav class="links" aria-label="报告导航">
<a href="#weights">权重实验</a><a href="#sampling">采样实验</a><a href="report.md">完整报告</a>
</nav>
</header>
<div class="body">
<section>
<h2>实验条件与主要发现</h2>
<p>在 5°、10°、15° 三种初始倾角下逐一比较三组角度权重。采样实验先用线性模型计算稳定边界，再用相同推力限幅下的非线性响应检验两种增益。</p>
<div class="cards">
  <div class="card"><div class="number">−{displacement_drop:.1f}%</div><div>10° 工况小车最大位移</div><div class="note">高角度权重相对低角度权重</div></div>
  <div class="card"><div class="number">+{force_rise:.1f}%</div><div>10° 工况峰值推力</div><div class="note">高角度权重相对低角度权重</div></div>
  <div class="card"><div class="number">{critical_ms:.1f} ms</div><div>连续增益的线性稳定边界</div><div class="note">小车倒立摆模型，零阶保持</div></div>
</div>
<figure><img src="pictures/cart_pendulum_model.png" alt="小车倒立摆及正方向示意"><figcaption>图 1　模型示意。摆杆向左倾斜时角度为正。</figcaption></figure>
</section>
<section id="weights">
<h2>权重对平衡过程的影响</h2>
<p>控制器每 0.05 秒更新一次。下图展示 10° 初始倾角下，摆角、小车位移和控制力随时间的变化。</p>
<figure><a href="pictures/weight_responses.png"><img src="pictures/weight_responses.png" alt="不同角度权重下的非线性响应曲线，点击查看原图"></a><figcaption>图 2　相同初始状态下的三组控制器响应。</figcaption></figure>
<p>在 10° 工况下，角度权重由 25 提高到 400，小车回到原点 ±1 cm 内的时间从 {float(low["cart_settling_s"]):.2f} s 延长到 {float(high["cart_settling_s"]):.2f} s。基准组的摆角在 {float(base["settling_s"]):.2f} s 进入容差带，高权重组用时 {float(high["settling_s"]):.2f} s。</p>
<figure><a href="pictures/weight_metrics.png"><img src="pictures/weight_metrics.png" alt="三种角度和三组权重的指标对比，点击查看原图"></a><figcaption>图 3　摆角调节时间、小车回位时间、最大位移和峰值推力。</figcaption></figure>
<h3>九组结果</h3>
<div class="table-scroll" tabindex="0" role="region" aria-label="九组工况指标">
<table><thead><tr><th>初始倾角</th><th>角度权重</th><th>摆角调节</th><th>小车回位</th><th>最大位移</th><th>峰值推力</th><th>推力 RMS</th></tr></thead><tbody>{''.join(table)}</tbody></table>
</div>
<p class="note">摆角 ±0.5° 和小车位置 ±1 cm 为调节容差。进入容差带后必须保持到仿真结束，且至少持续 1 s。</p>
<h3>动态过程</h3>
<figure><img src="video/weight_comparison_10deg.gif" alt="三个不同角度权重下倒立摆的同步动画"><figcaption>图 4　10° 初始倾角下的三组同步动画，红色箭头表示推力。</figcaption></figure>
</section>
<section id="sampling">
<h2>采样周期对闭环的影响</h2>
<p>将连续 LQR 增益直接用于零阶保持系统，并与每个采样周期重新设计的 DLQR 比较。两组使用同一个连续二次型代价；离散化时保留状态和输入交叉项。</p>
<figure><a href="pictures/sampling_comparison.png"><img src="pictures/sampling_comparison.png" alt="采样周期下的闭环谱半径与代价比，点击查看原图"></a><figcaption>图 5　线性模型，初始摆角 10°，输入无幅值限制。</figcaption></figure>
<p>直接采用连续增益时，实极点在约 <strong>{critical_ms:.1f} ms</strong> 穿过 −1，采样点上的振荡模态失稳。</p>
<figure><a href="pictures/sampling_nonlinear.png"><img src="pictures/sampling_nonlinear.png" alt="两个采样周期下的非线性摆角与推力响应，点击查看原图"></a><figcaption>图 6　50 ms 与 80 ms 的非线性响应。初始倾角 10°，推力限幅 ±10 N。</figcaption></figure>
<div class="callout">80 ms 工况下，连续增益有 <strong>{float(c80["saturation_percent"]):.0f}%</strong> 的采样周期发生限幅，最后 2 s 的摆角绝对峰值为 {float(c80["last_2s_peak_angle_deg"]):.2f}°。DLQR 在 <strong>{float(d80["settling_s"]):.2f} s</strong> 达到摆角容差，且全程无需限幅。</div>
<figure><a href="video/sampling_comparison_80ms.gif"><img src="video/sampling_comparison_80ms.gif" alt="80 ms 下连续 LQR 增益和直接设计 DLQR 的并排动画，带同步摆角游标" loading="lazy"></a><figcaption>图 7　两个控制器同步播放。下方曲线的游标与小车动画对应，浅绿色区域为 ±0.5° 容差带。</figcaption></figure>
</section>
<section>
<h2>查看完整材料</h2>
<p>详细方程、参数、全部表格和参考资料见 <a href="report.md">实验报告</a>；运行步骤和目录说明见 <a href="README.md">README</a>。原始数据位于 results 文件夹，图表位于 pictures 文件夹，动画位于 video 文件夹。</p>
<p>模型线性化、离散可控性、Riccati 方程残差和连续代价积分均已做数值校验。</p>
</section>
</div></main></body></html>"""
    output = ROOT / "结果阅览.html"
    output.write_text(content, encoding="utf-8")
    print(f"已生成：{output}")


if __name__ == "__main__":
    main()
