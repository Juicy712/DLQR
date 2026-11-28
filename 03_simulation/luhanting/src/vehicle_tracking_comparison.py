"""Four path trackers controlling the same linear bicycle vehicle plant."""
from pathlib import Path
import csv
from shutil import copy2
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Polygon, Arc

from vehicle_dlqr import design, design_dynamic, road

DT, LF, LR = 0.05, 1.2, 1.6
L = LF + LR
M, IZ, CF, CR = 1500., 2500., 80000., 80000.
OUT = Path(__file__).resolve().parent.parent / "results" / "四方法动力学"
REPORT_IMAGES = OUT.parents[1] / "pictures"
NAMES = ("DLQR_base", "DLQR_preview", "DLQR_dynamic", "PID_preview")
LABELS = dict(zip(NAMES, ("基础 DLQR", "预瞄 DLQR", "动力学 DLQR", "预瞄 PID")))
STYLES = dict(zip(NAMES, ("-", "--", "-.", ":")))

grid = np.linspace(-20, 120, 14001)
ry = road(grid, 5.)[0]
arc = np.r_[0., np.cumsum(np.hypot(np.diff(grid), np.diff(ry)))]
arc -= np.interp(0, grid, arc)


def project_onto_road(x, y):
    """Return the projection abscissa, height and first two road derivatives."""
    p = x
    for _ in range(8):
        h, slope, second = road(p, 5.)
        p = p - ((p-x)+(h-y)*slope)/(1+slope*slope+(h-y)*second)
    h, slope, second = road(p, 5.)
    return p, h, slope, second


def projection(x, y):
    p, h, slope, second = project_onto_road(x, y)
    heading = np.arctan(slope)
    error = (y-h)*np.cos(heading) - (x-p)*np.sin(heading)
    return np.interp(p, grid, arc), error, heading, second/(1+slope*slope)**1.5


def simulate(speed, method):
    # State is CG position, heading, CG lateral velocity and yaw rate.
    x, y, psi, vy, yaw = LR, -0.15, 0., 0., 0.
    steer, integral, previous_error = 0., 0., None
    if method == "DLQR_dynamic":
        gain, _ = design_dynamic(speed, DT, M, IZ, LF, LR, CF, CR)
    elif method in ("DLQR_base", "DLQR_preview"):
        gain, _ = design(speed, weight_r=16.)
    elif method != "PID_preview":
        raise ValueError(f"Unknown method: {method}")
    # 预瞄时间：预瞄 DLQR 0.2 s，动力学 DLQR 0.3 s，预瞄 PID 0.5 s。
    preview_distance = {"DLQR_preview": 0.2, "DLQR_dynamic": 0.3}.get(method, 0.5) * speed
    understeer = M / L * (LR / CF - LF / CR)
    rows = []
    for k in range(1000):
        rear_x = x-LR*np.cos(psi)
        rear_y = y-LR*np.sin(psi)
        s, e, tangent, curvature = projection(rear_x, rear_y)
        angle = np.arctan2(np.sin(psi-tangent), np.cos(psi-tangent))
        if method == "DLQR_base":
            command = np.arctan(L * curvature) - gain @ [e, angle]
        elif method in ("DLQR_preview", "DLQR_dynamic"):
            preview_x = np.interp(s + preview_distance, arc, grid)
            _, slope, second = road(preview_x, 5.)
            preview_curvature = second / (1 + slope**2)**1.5
            if method == "DLQR_preview":
                command = np.arctan(L * preview_curvature) - gain @ [e, angle]
            else:
                rear_vy = vy - LR * yaw
                e_dot = speed * np.sin(angle) + rear_vy * np.cos(angle)
                s_dot = (speed * np.cos(angle) - rear_vy * np.sin(angle)) / (1 - curvature * e)
                angle_dot = yaw - curvature * s_dot
                # The steady rear-axle slip allows nonzero heading error at zero path error.
                steady_angle = M * speed**2 * LF / (L * CR) * curvature
                state_error = [e, e_dot, angle - steady_angle, angle_dot]
                command = (L + understeer * speed**2) * preview_curvature - gain @ state_error
        else:
            px = rear_x + preview_distance * np.cos(psi)
            py = rear_y + preview_distance * np.sin(psi)
            _, preview_error, _, _ = projection(px, py)
            derivative = 0. if previous_error is None else (preview_error - previous_error) / DT
            integral = np.clip(integral + preview_error * DT, -1., 1.)
            previous_error = preview_error
            command = -0.28 * preview_error - 0.025 * integral - 0.08 * derivative
        target = np.clip(command, -np.deg2rad(25), np.deg2rad(25))
        new_steer = steer + np.clip(target-steer, -np.deg2rad(40)*DT, np.deg2rad(40)*DT)
        rate = np.rad2deg(new_steer-steer)/DT
        steer = new_steer
        rows.append([k*DT,s,rear_x,rear_y,psi,e,angle,curvature,command,steer,rate,vy,yaw])
        if s >= 90:
            break
        # RK4 integration with held front-wheel angle.
        def derivative(state):
            X, Y, heading, lateral_v, r = state
            fyf = CF*(steer-(lateral_v+LF*r)/speed)
            fyr = CR*(-(lateral_v-LR*r)/speed)
            return np.array([speed*np.cos(heading)-lateral_v*np.sin(heading),
                             speed*np.sin(heading)+lateral_v*np.cos(heading),
                             r, (fyf+fyr)/M-speed*r, (LF*fyf-LR*fyr)/IZ])
        state = np.array([x,y,psi,vy,yaw])
        for _ in range(5):
            h = DT/5
            a = derivative(state)
            b = derivative(state+h*a/2)
            c = derivative(state+h*b/2)
            d = derivative(state+h*c)
            state += h*(a+2*b+2*c+d)/6
        x,y,psi,vy,yaw = state
    data = np.array(rows)
    assert s >= 90 and np.isfinite(data).all() and (np.diff(data[:,1]) > 0).all()
    return data


def metric(data):
    s = np.linspace(0, 90, 901)
    e = np.interp(s, data[:,1], data[:,5])*100
    idx = np.maximum(0, np.searchsorted(data[:,1], s, side="right")-1)
    result = [np.sqrt(np.mean(e**2)), max(abs(e)),
              np.sqrt(np.mean(data[idx,10]**2)), np.max(abs(data[idx,9]))*180/np.pi]
    for left,right in [(20,35),(35,48),(48,65)]:
        mask = (s>=left)&(s<right)
        result.append(np.max(abs(e[mask])))
    return result


def draw_kinematic_model():
    """Geometric car model with a rear-axle reference point."""
    fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
    theta = np.deg2rad(18)
    rot = np.array([[np.cos(theta), -np.sin(theta)],
                    [np.sin(theta), np.cos(theta)]])

    def p(x, y):
        return rot @ np.array([x, y])

    def line(a, b, **kw):
        ax.plot(*np.array([p(*a), p(*b)]).T, **kw)

    def arrow(a, b, color):
        ax.annotate("", xy=p(*b), xytext=p(*a),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=2,
                                    mutation_scale=15))

    body = [p(*q) for q in [(-.55,-.62),(3.35,-.62),(3.35,.62),(-.55,.62)]]
    ax.add_patch(Polygon(body, closed=True, facecolor="#e9f1f4",
                         edgecolor="#31505e", lw=1.7))
    cabin = [p(*q) for q in [(.6,-.46),(2.2,-.46),(2.52,-.32),
                              (2.52,.32),(2.2,.46),(.6,.46)]]
    ax.add_patch(Polygon(cabin, closed=True, facecolor="#b8d4dd",
                         edgecolor="#75949d", lw=1))
    line((0,0),(2.8,0), color="#53636b", ls="--", lw=1.8)
    for x in (0,2.8):
        line((x,-.75),(x,.75), color="#53636b", lw=1.7)
        ax.plot(*p(x,0), "o", color="#25363f", ms=5)
    for side in (-.72,.72):
        line((-.3,side),(.3,side), color="#25363f", lw=9, solid_capstyle="round")
        d = np.array([np.cos(.3),np.sin(.3)])*.3
        line((2.8-d[0],side-d[1]),(2.8+d[0],side+d[1]),
             color="#25363f", lw=9, solid_capstyle="round")
    arrow((0,0),(1.05,0),"#176987")
    arrow((2.8,0),(3.6,.25),"#176987")
    ax.text(*p(.32,-.26),r"$v_r$",color="#176987",fontsize=14)
    ax.text(*p(3.38,.35),r"$v_f$",color="#176987",fontsize=14)
    ax.text(*p(-.43,-.28),r"$R$",fontsize=13)
    ax.text(*p(2.55,-.30),r"$F$",fontsize=13)
    ax.add_patch(Arc(p(2.8,0),.9,.9,theta1=18,theta2=35,color="#b34c24",lw=1.7))
    ax.text(*p(3.25,.28),r"$\delta$",color="#b34c24",fontsize=14)
    line((0,-1.17),(2.8,-1.17),color="#53636b",lw=1)
    for x in (0,2.8):
        line((x,-1.07),(x,-1.27),color="#53636b",lw=1)
    ax.text(*p(1.35,-1.48),r"$L$",fontsize=14)
    origin = (-1.9,-1.75)
    ax.annotate("",xy=(4,-1.75),xytext=origin,arrowprops=dict(arrowstyle="-|>",lw=1.6))
    ax.annotate("",xy=(-1.9,2.6),xytext=origin,arrowprops=dict(arrowstyle="-|>",lw=1.6))
    ax.text(4.1,-1.8,"X",fontsize=13)
    ax.text(-1.98,2.7,"Y",fontsize=13)
    ax.add_patch(Arc(origin,1.6,1.6,theta1=0,theta2=18,color="#414b50"))
    ax.plot([origin[0],origin[0]+1.3*np.cos(theta)],
            [origin[1],origin[1]+1.3*np.sin(theta)],":",color="#414b50")
    ax.text(-.9,-1.57,r"$\psi$",fontsize=13)
    ax.set(xlim=(-2.2,4.5),ylim=(-2.1,3.0),aspect="equal")
    ax.axis("off")
    fig.savefig(OUT/"kinematic_model.png",dpi=200)
    plt.close(fig)


def draw_vehicle_model():
    """Four-wheel vehicle illustration of the equivalent single-track model."""
    fig, ax = plt.subplots(figsize=(10, 6), layout="constrained")
    angle = np.deg2rad(18)
    rotation = np.array([[np.cos(angle), -np.sin(angle)],
                         [np.sin(angle), np.cos(angle)]])

    def point(x, y):
        return rotation @ np.array([x, y])

    def line(a, b, **kwargs):
        ax.plot(*np.array([point(*a), point(*b)]).T, **kwargs)

    def arrow(a, b, color):
        ax.annotate("", xy=point(*b), xytext=point(*a),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=2,
                                    mutation_scale=15))

    body = np.array([point(*p) for p in [(-2.15,-.62),(1.85,-.62),
                                         (1.85,.62),(-2.15,.62)]])
    ax.add_patch(Polygon(body, closed=True, facecolor="#e9f1f4",
                         edgecolor="#31505e", lw=1.7))
    cabin = np.array([point(*p) for p in [(-1.05,-.46),(.62,-.46),
                                           (.96,-.32),(.96,.32),
                                           (.62,.46),(-1.05,.46)]])
    ax.add_patch(Polygon(cabin, closed=True, facecolor="#b8d4dd",
                         edgecolor="#75949d", lw=1.1))
    line((-1.6,0),(1.2,0), color="#31505e", lw=2, ls="--")
    line((-1.6,-.76),(-1.6,.76), color="#53636b", lw=2)
    line((1.2,-.76),(1.2,.76), color="#53636b", lw=2)
    for side in (-.72, .72):
        line((-1.91,side),(-1.29,side), color="#25363f", lw=9,
             solid_capstyle="round")
        wheel = np.array([np.cos(.3), np.sin(.3)])*.31
        line((1.2-wheel[0],side-wheel[1]),(1.2+wheel[0],side+wheel[1]),
             color="#25363f", lw=9, solid_capstyle="round")
    for x in (-1.6,0,1.2):
        ax.plot(*point(x,0), "o", color="#25363f", ms=5)
    ax.text(*point(-.2,-.32), r"$G$", fontsize=14)
    ax.text(*point(-2.16,-.23), "后轴", fontsize=11)
    ax.text(*point(1.43,-.28), "前轴", fontsize=11)
    arrow((0,0),(1.45,0), "#176987")
    arrow((0,0),(0,1.18), "#176987")
    ax.text(*point(.65,-.23), r"$v$", color="#176987", fontsize=14)
    ax.text(*point(-.35,1.12), r"$v_y$", color="#176987", fontsize=14)
    arrow((1.2,.1),(1.2,1.45), "#b34c24")
    arrow((-1.6,.1),(-1.6,1.45), "#b34c24")
    ax.text(*point(1.30,1.30), r"$F_{yf}$", color="#b34c24", fontsize=14)
    ax.text(*point(-1.45,1.30), r"$F_{yr}$", color="#b34c24", fontsize=14)
    for a,b,label in [(-1.6,0,r"$l_r$"),(0,1.2,r"$l_f$")]:
        line((a,-1.18),(b,-1.18), color="#53636b", lw=1)
        line((a,-1.08),(a,-1.28), color="#53636b", lw=1)
        line((b,-1.08),(b,-1.28), color="#53636b", lw=1)
        ax.text(*point((a+b)/2-.12,-1.48),label,fontsize=14)
    center = point(1.2,0)
    ax.add_patch(Arc(center,.85,.85,angle=0,theta1=18,theta2=35,
                     color="#b34c24",lw=1.7))
    ax.text(*point(1.65,.22),r"$\delta$",color="#b34c24",fontsize=14)
    ax.annotate("",xy=(3.1,-2.35),xytext=(-3.6,-2.35),
                arrowprops=dict(arrowstyle="-|>",lw=1.6,color="#414b50"))
    ax.annotate("",xy=(-3.6,2.55),xytext=(-3.6,-2.35),
                arrowprops=dict(arrowstyle="-|>",lw=1.6,color="#414b50"))
    ax.text(3.2,-2.4,"X",fontsize=13)
    ax.text(-3.67,2.64,"Y",fontsize=13)
    ax.add_patch(Arc((-3.6,-2.35),1.65,1.65,theta1=0,theta2=18,color="#414b50"))
    ax.plot([-3.6, -3.6 + 1.3*np.cos(angle)],
            [-2.35, -2.35 + 1.3*np.sin(angle)], color="#414b50", ls=":", lw=1.2)
    ax.text(-2.6,-2.17,r"$\psi$",fontsize=13)
    ax.set_aspect("equal")
    ax.set_xlim(-3.95,3.6)
    ax.set_ylim(-2.65,2.95)
    ax.axis("off")
    fig.savefig(OUT/"vehicle_model.png",dpi=200)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for font in ("Microsoft YaHei", "SimHei"):
        if font in font_manager.get_font_names():
            plt.rcParams["font.family"] = font
            break
    plt.rcParams["axes.unicode_minus"] = False
    REPORT_IMAGES.mkdir(exist_ok=True)
    fig, axes = plt.subplots(3, 2, figsize=(11, 8), sharex=True, layout="constrained")
    table = []
    runs = {}
    for i, speed in enumerate((6,10,14)):
        for name in NAMES:
            data = runs[speed, name] = simulate(speed, name)
            np.savetxt(OUT/f"{name}_{speed}.csv", data, delimiter=",", comments="",
                       header="t_s,s_m,rear_x_m,rear_y_m,psi_rad,ey_m,epsi_rad,kappa,command_rad,steer_rad,rate_deg_s,vy_m_s,yaw_rad_s")
            table.append([speed,name,*metric(data)])
            axes[i,0].plot(data[:,1],data[:,5]*100,label=LABELS[name], linestyle=STYLES[name])
            axes[i,1].plot(data[:,1],np.rad2deg(data[:,9]),label=LABELS[name], linestyle=STYLES[name])
        for ax in axes[i]:
            ax.axvspan(35,48,color="gray",alpha=.12)
            ax.grid(alpha=.2)
            ax.set_xlim(0,90)
        axes[i,0].set_ylabel(f"{speed} m/s 误差 (cm)")
        axes[i,1].set_ylabel("前轮转角 (°)")
    axes[0,0].set_title("后轴横向误差")
    axes[0,1].set_title("实际前轮转角")
    axes[0,0].legend(ncol=2)
    for ax in axes[-1]:
        ax.set_xlabel("后轴投影里程 (m)")
    fig.savefig(OUT/"comparison.png",dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(10, 3.5), layout="constrained")
    path_x = np.linspace(0, 90, 600)
    ax.plot(path_x, road(path_x, 5.)[0], "k--", label="参考路径")
    for name in NAMES:
        data = runs[14, name]
        ax.plot(data[:,2], data[:,3], label=LABELS[name], linestyle=STYLES[name])
    ax.set(xlabel="全局 X (m)", ylabel="全局 Y (m)",
           title="14 m/s 后轴轨迹（横纵轴尺度不同）")
    ax.grid(alpha=.2)
    ax.legend(ncol=3)
    fig.savefig(OUT/"trajectory.png", dpi=160)
    plt.close(fig)
    with (OUT/"metrics.csv").open("w",encoding="utf-8",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["speed","method","rms_cm","max_cm","rate_rms_deg_s","steer_max_deg","entry_cm","switch_cm","exit_cm"])
        writer.writerows(table)
    for filename in ("comparison.png", "trajectory.png"):
        copy2(OUT / filename, REPORT_IMAGES / filename)
    for row in table:
        print(row)


if __name__ == "__main__":
    main()
