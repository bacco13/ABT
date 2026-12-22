"""Plot the CSV exports from the tyre_summary Rust example."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

PRESSURE_COLORS = ('#2766a6', '#00806c', '#c66b25')
LOAD_COLORS = ('#2766a6', '#00806c', '#c66b25', '#8b4997')
CAMBER_COLORS = ('#425261', '#266aa0', '#00806c', '#a38216', '#c25c2b', '#8b4997')
AXLE_COLORS = ('#205d9e', '#b72e31')
AXLES = ('Front', 'Rear')


def read_csv(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle))


def setup_figure(title, subtitle):
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.9), layout='constrained', facecolor='white')
    fig.suptitle(title, fontsize=15, fontweight='bold')
    fig.supxlabel(subtitle, fontsize=9, color='#425261')
    for ax in axes:
        ax.grid(alpha=0.23)
        ax.set_axisbelow(True)
        ax.spines[['right', 'top']].set_visible(False)
    return fig, axes


def stiffness_figure(data, baseline=None, speed=100):
    fig, axes = setup_figure('Front tyre stiffness', f'{speed:g} km/h · ±0.5° central difference · free rolling for camber thrust')
    for pressure, color in zip((20, 25, 30), PRESSURE_COLORS):
        group = sorted((r for r in data if int(r['pressure_psi']) == pressure), key=lambda row: float(row['fz_N']))
        for ax, key in zip(axes, ('cfy_N_per_deg', 'hfy_N_per_deg')):
            ax.plot([float(r['fz_N']) / 1000 for r in group], [float(r[key]) for r in group],
                    color=color, linewidth=1.7, marker='.', markersize=3, label=f'{pressure} psi')
        if baseline:
            previous = sorted((r for r in baseline if int(r['pressure_psi']) == pressure),
                              key=lambda row: float(row['fz_N']))
            for ax, key in zip(axes, ('cfy_N_per_deg', 'hfy_N_per_deg')):
                ax.plot([float(r['fz_N']) / 1000 for r in previous],
                        [float(r[key]) for r in previous], color=color, alpha=0.52,
                        linewidth=1.2, linestyle='--')
    for ax, subtitle, label in zip(axes, ('Cornering · zero camber', 'Camber thrust · zero slip angle'),
                                  (r'$C_{Fy}$ [N/deg]', r'$H_{Fy}$ [N/deg]')):
        ax.set_title(subtitle, loc='left', fontsize=11)
        ax.set(xlabel=r'Normal load $F_z$ [kN]', ylabel=label, xlim=(1, 12))
        ax.set_ylim(bottom=0)
        ax.xaxis.set_major_locator(MultipleLocator(2))
        handles, labels = ax.get_legend_handles_labels()
        if baseline:
            handles.append(Line2D([0], [0], color='#5b6570', linestyle='--'))
            labels.append('Previous model')
        ax.legend(handles, labels, frameon=False, fontsize=9)
    return fig


def curve_data(data, series, load, camber, x_key, y_key, y_scale=1e-3):
    group = [r for r in data if r['series'] == series and int(r['fz_N']) == load
             and int(r['camber_deg']) == camber]
    group.sort(key=lambda row: float(row[x_key]))
    scale = 100 if x_key == 'kappa' else 1
    return [scale * float(r[x_key]) for r in group], [y_scale * float(r[y_key] or "nan") for r in group]


def pure_figure(data, speed=100):
    fig, axes = setup_figure('Pure-slip force curves', f'25 psi · {speed:g} km/h · 0° camber · steady carcass')
    for load, color in zip((2000, 4000, 6000, 8000), LOAD_COLORS):
        for ax, series, x_key, y_key in zip(axes, ('lateral', 'longitudinal'), ('alpha_deg', 'kappa'), ('fy_N', 'fx_N')):
            x, y = curve_data(data, series, load, 0, x_key, y_key)
            ax.plot(x, y, color=color, linewidth=1.8, label=f'{load / 1000:g} kN')
    for ax, subtitle, xlabel, ylabel in zip(axes, ('Pure lateral', 'Pure longitudinal'),
                                            (r'Slip angle $\alpha$ [deg]', r'Longitudinal slip $\kappa$ [%]'),
                                            (r'Lateral force $F_y$ [kN]', r'Longitudinal force $F_x$ [kN]')):
        ax.set_title(subtitle, loc='left', fontsize=11)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        ax.axhline(0.0, color='#9ca8b4', linewidth=0.7)
        ax.legend(frameon=False, fontsize=9, ncol=2)
    return fig


def axle_legend(fig, levels, styles, unit):
    axle_handles = [Line2D([0], [0], color=color, label=axle, linewidth=2)
                    for axle, color in zip(AXLES, AXLE_COLORS)]
    level_handles = [Line2D([0], [0], color='#535d68', linestyle=style, label=f'{level:g} {unit}')
                     for level, style in zip(levels, styles)]
    fig.set_layout_engine(None)
    fig.subplots_adjust(left=0.085, right=0.99, bottom=0.15, top=0.80, wspace=0.26)
    fig.legend(handles=axle_handles + level_handles, loc='upper center', bbox_to_anchor=(0.5, 0.915),
               ncols=len(axle_handles) + len(level_handles), frameon=False, fontsize=9)


def axle_stiffness_figure(front, rear, speed):
    subtitle = f'{speed:g} km/h · ±0.5° centred differences · free rolling for camber stiffness'
    fig, axes = setup_figure('Front and rear tyre stiffness', subtitle)
    pressures = (20, 25, 30)
    styles = ('--', '-', ':')
    measures = (('cfy_N_per_deg', 'Cornering stiffness', r'$C_{Fy}$ [kN/deg]'),
                ('hfy_N_per_deg', 'Camber stiffness', r'$H_{Fy}$ [kN/deg]'))
    for ax, (key, title, ylabel) in zip(axes, measures):
        for data, color in zip((front, rear), AXLE_COLORS):
            for pressure, style in zip(pressures, styles):
                rows = sorted((r for r in data if float(r['pressure_psi']) == pressure),
                              key=lambda r: float(r['fz_N']))
                ax.plot([float(r['fz_N']) / 1000 for r in rows],
                        [float(r[key]) / 1000 for r in rows], color=color, linestyle=style,
                        linewidth=2 if pressure == 25 else 1.5)
        ax.set_title(title, loc='left', fontsize=11)
        ax.set(xlabel=r'Normal load $F_z$ [kN]', ylabel=ylabel, xlim=(1, 12), ylim=(0, None))
        ax.xaxis.set_major_locator(MultipleLocator(2))
    axle_legend(fig, pressures, styles, 'psi')
    axes[1].axhline(1, color='#9ca8b4', linewidth=0.9, linestyle='-.')
    return fig


def axle_slip_figure(front, rear, speed):
    fig, axes = setup_figure('Front and rear pure-slip curves', f'25 psi · {speed:g} km/h · upright · steady carcass')
    loads = (2, 4, 6, 8)
    styles = (':', '--', '-.', '-')
    measures = (('lateral', 'alpha_deg', 'fy_N', 'Pure lateral', r'Slip angle $\alpha$ [deg]', r'$F_y$ [kN]'),
                ('longitudinal', 'kappa', 'fx_N', 'Pure longitudinal', r'Longitudinal slip $\kappa$ [%]', r'$F_x$ [kN]'))
    for ax, (series, x_key, y_key, title, xlabel, ylabel) in zip(axes, measures):
        ax.axhline(0, color='#9ca8b4', linewidth=0.7)
        ax.axvline(0, color='#9ca8b4', linewidth=0.7)
        for data, color in zip((front, rear), AXLE_COLORS):
            for load, style in zip(loads, styles):
                x, y = curve_data(data, series, load * 1000, 0, x_key, y_key)
                ax.plot(x, y, color=color, linestyle=style, linewidth=1.7)
        ax.set_title(title, loc='left', fontsize=11)
        ax.set(xlabel=xlabel, ylabel=ylabel)
    axle_legend(fig, loads, styles, 'kN')
    return fig


def axle_crown_figure(front, rear):
    fig, ax = plt.subplots(figsize=(8.0, 3.7), layout='constrained')
    fig.suptitle('Inflated tread crown', fontsize=15, fontweight='bold')
    for data, axle, color in zip((front, rear), AXLES, AXLE_COLORS):
        width = [1000 * float(r['y_m']) for r in data]
        drop = [1000 * float(r['drop_m']) for r in data]
        ax.plot([-y for y in width[:0:-1]] + width, [-z for z in drop[:0:-1]] + [-z for z in drop],
                label=f'{axle} · {2 * width[-1]:.0f} mm', linewidth=2, color=color)
    ax.set(xlabel='Lateral position [mm]', ylabel='Radial position relative to centre [mm]')
    ax.set_title('25 psi gauge pressure', loc='left', fontsize=10)
    ax.grid(alpha=0.23)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='lower center', ncol=2, frameon=False)
    return fig


def camber_figure(data, speed=100):
    subtitle = f'5 kN · 25 psi · {speed:g} km/h · zero applied wheel torque'
    fig, axes = setup_figure('Lateral force under camber', subtitle)
    for camber, color in zip(range(6), CAMBER_COLORS):
        x, y = curve_data(data, 'cambered_lateral', 5000, camber, 'alpha_deg', 'fy_N')
        for ax in axes:
            ax.plot(x, y, color=color, linewidth=1.7, label=f'{camber}°')
    axes[0].set_title('Full slip sweep', loc='left', fontsize=11)
    axes[1].set_title('Near zero slip', loc='left', fontsize=11)
    axes[0].set_xlim(-12, 12)
    axes[1].set(xlim=(-2.5, 2.5), ylim=(-7.4, 7.4))
    for ax in axes:
        ax.set(xlabel=r'Slip angle $\alpha$ [deg]', ylabel=r'Lateral force $F_y$ [kN]')
        ax.axhline(0.0, color='#9ca8b4', linewidth=0.7)
        ax.axvline(0.0, color='#9ca8b4', linewidth=0.7)
    axes[0].legend(frameon=False, fontsize=9, ncol=2, title='Camber')
    return fig


def moment_figure(data, speed=100):
    fig, axes = setup_figure('Self-aligning moment', f'25 psi · {speed:g} km/h · steady carcass')
    for load, color in zip((2000, 4000, 6000, 8000), LOAD_COLORS):
        x, y = curve_data(data, 'lateral', load, 0, 'alpha_deg', 'mz_Nm', y_scale=1)
        axes[0].plot(x, y, color=color, linewidth=1.8, label=f'{load / 1000:g} kN')
    for camber, color in zip(range(6), CAMBER_COLORS):
        x, y = curve_data(data, 'cambered_lateral', 5000, camber, 'alpha_deg', 'mz_Nm', y_scale=1)
        axes[1].plot(x, y, color=color, linewidth=1.7, label=f'{camber}°')
    axes[0].set_title('Upright · nominal longitudinal slip zero', loc='left', fontsize=11)
    axes[1].set_title('5 kN · zero applied wheel torque', loc='left', fontsize=11)
    for ax in axes:
        ax.set(xlabel=r'Slip angle $\alpha$ [deg]', ylabel=r'Self-aligning moment $M_z$ [N m]')
        ax.axhline(0, color='#9ca8b4', linewidth=0.7)
        ax.legend(frameon=False, fontsize=9, ncol=2)
    return fig


def warp_fields(data):
    fields = []
    for alpha in (0, 1, 2):
        rows = sorted((r for r in data if float(r['alpha_deg']) == alpha),
                      key=lambda r: (float(r['y_m']), float(r['x_m'])))
        x = np.unique([float(r['x_m']) * 1000 for r in rows])
        y = np.unique([float(r['y_m']) * 1000 for r in rows])
        displacements = [np.array([float(r[key]) * 1000 for r in rows]).reshape(len(y), len(x))
                         for key in ('lateral_warp_m', 'axial_warp_m')]
        fields.append((x, y, displacements))
    return fields


def warp_figures(data, speed=100):
    fields = warp_fields(data)
    labels = (r'Lateral warp $\delta u_y$', r'Fore–aft warp $\delta u_x$')
    operating = f'5 kN · 25 psi · {speed:g} km/h · upright · zero applied wheel torque'
    fig, axes = plt.subplots(2, 3, figsize=(11.4, 8.2), layout='constrained', sharex=True, sharey=True)
    fig.suptitle('Widthwise belt warp across the crown', fontsize=15, fontweight='bold')
    fig.supxlabel(f'{operating}\nCrown field over the centre contact chord', fontsize=9, color='#425261')
    for i, label in enumerate(labels):
        peak = max(max(np.max(np.abs(disp[i])) for _, _, disp in fields), 1e-6)
        levels = np.linspace(-peak, peak, 28)
        for j, (x, y, disp) in enumerate(fields):
            ax = axes[i, j]
            mappable = ax.contourf(x, y, disp[i], levels=levels, cmap='RdBu')
            ax.axvline(0, color='#5a6670', linewidth=0.65, linestyle=':', alpha=0.8)
            ax.set_aspect('equal')
            if i == 0:
                ax.set_title(f'Slip angle {j}°', fontweight='semibold')
            if j == 0:
                ax.set_ylabel('Across crown $y$ [mm]')
            if i == 1:
                ax.set_xlabel('Fore–aft $x$ [mm]')
        fig.colorbar(mappable, ax=axes[i], shrink=0.90, ticks=np.linspace(-peak, peak, 5),
                     format='%.2f', label=f'{label} [mm]')

    sections, lines = setup_figure('Widthwise belt warp at the centre of the contact chord', operating)
    for ax, i, label in zip(lines, range(2), labels):
        for alpha, (x, y, disp), color in zip(range(3), fields, CAMBER_COLORS):
            ax.plot(y, disp[i][:, np.argmin(np.abs(x))], color=color, label=f'{alpha}°', linewidth=1.8)
        ax.set_title(label, loc='left', fontsize=11)
        ax.set(xlabel='Across crown $y$ [mm]', ylabel='Displacement [mm]')
        ax.axhline(0, color='#9ca8b4', linewidth=0.7)
        ax.legend(frameon=False, fontsize=9, title='Slip angle')
    return fig, sections


def wheel_figure(data, baseline=None, speed=100):
    fig, axes = setup_figure('Wheel speed and longitudinal force in camber',
                             f'5 kN · 25 psi · {speed:g} km/h · zero lateral slip')
    series = sorted((r for r in data if r['series'] == 'cambered_lateral'
                     and float(r['alpha_deg']) == 0), key=lambda r: float(r['camber_deg']))
    camber = [float(r['camber_deg']) for r in series]
    omega = [float(r['omega_rad_s']) for r in series]
    fixed_omega = omega[0] / (1 + float(series[0]['kappa']))
    axes[0].plot(camber, omega, 'o-', color=CAMBER_COLORS[1], label='Free rolling')
    axes[0].axhline(fixed_omega, linestyle='--', color=CAMBER_COLORS[0], label='Fixed nominal speed')
    axes[1].plot(camber, [float(r['fx_N']) / 1000 for r in series], 'o-',
                 color=CAMBER_COLORS[1], label='Free rolling')
    if baseline:
        previous = sorted((r for r in baseline if r['series'] == 'cambered_lateral'
                           and float(r['alpha_deg']) == 0), key=lambda r: float(r['camber_deg']))
        axes[1].plot([float(r['camber_deg']) for r in previous],
                     [float(r['fx_N']) / 1000 for r in previous], 'o--',
                     color=CAMBER_COLORS[0], label='Previous sweep')
    for ax, label in zip(axes, (r'Wheel speed $\omega$ [rad/s]', r'Longitudinal force $F_x$ [kN]')):
        ax.set(xlabel=r'Camber $\gamma$ [deg]', ylabel=label)
        ax.legend(frameon=False, fontsize=9)
    axes[1].axhline(0.0, color='#9ca8b4', linewidth=0.7)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--speed', type=float, default=100, help='Test speed in km/h')
    parser.add_argument('--baseline', type=Path, help='Folder containing the previous stiffness and force CSVs')
    parser.add_argument('--rear', type=Path, help='Rear axle export for a front versus rear comparison')
    args = parser.parse_args()
    folder = args.folder
    stiffness = read_csv(folder / 'stiffness.csv')
    forces = read_csv(folder / 'force_curves.csv')
    baseline_stiffness = read_csv(args.baseline / 'stiffness.csv') if args.baseline else None
    baseline_forces = read_csv(args.baseline / 'force_curves.csv') if args.baseline else None
    figures = [('tyre_stiffness_summary', stiffness_figure(stiffness, baseline_stiffness, args.speed)),
               ('tyre_pure_slip_curves', pure_figure(forces, args.speed)),
               ('tyre_camber_force_curves', camber_figure(forces, args.speed)),
               ('tyre_aligning_moment_curves', moment_figure(forces, args.speed)),
               ('tyre_camber_wheel_balance', wheel_figure(forces, baseline_forces, args.speed))]
    warp = folder / 'warp_displacements.csv'
    if warp.is_file():
        maps, sections = warp_figures(read_csv(warp), args.speed)
        figures.extend([('tyre_warp_displacement_fields', maps), ('tyre_warp_cross_sections', sections)])
    if args.rear:
        rear_stiffness = read_csv(args.rear / 'stiffness.csv')
        rear_forces = read_csv(args.rear / 'force_curves.csv')
        comparison = [('tyre_front_rear_stiffness', axle_stiffness_figure(stiffness, rear_stiffness, args.speed)),
                      ('tyre_front_rear_pure_slip', axle_slip_figure(forces, rear_forces, args.speed))]
        crowns = folder / 'inflated_crown.csv', args.rear / 'inflated_crown.csv'
        if all(path.is_file() for path in crowns):
            comparison.append(('tyre_front_rear_crown', axle_crown_figure(*map(read_csv, crowns))))
        figures = comparison + figures
    with PdfPages(folder / 'tyre_summary_figures.pdf') as pdf:
        for name, fig in figures:
            fig.savefig(folder / f'{name}.png', dpi=170)
            pdf.savefig(fig)
            plt.close(fig)


if __name__ == '__main__':
    main()
