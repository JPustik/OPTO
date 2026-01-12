# ============================================================
# ВИРТУАЛЬНЫЙ ЛАБОРАТОРНЫЙ СТЕНД ОПТИЧЕСКОГО РЕФЛЕКТОМЕТРА
# Полная программная реализация по ТЗ
# Язык: Python
# Графический интерфейс: Tkinter + Matplotlib
#
# Данный код реализует:
#  - математическую модель оптического рефлектометра (ОР);
#  - режимы ПОДКЛЮЧЕНИЕ, СВАРКА / СКОЛ, РЕФЛЕКТОГРАММА;
#  - два волоконных световода (ВС1 и ВС2);
#  - сварку между ВС;
#  - отображение рефлектограммы в логарифмическом масштабе;
#  - добавление шума ФПУ;
#  - графический пользовательский интерфейс.
#
# Код снабжён подробными комментариями и может использоваться
# как учебный, демонстрационный и отчётный материал.
# ============================================================

import numpy as np
import tkinter as tk
from tkinter import ttk
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

# ============================================================
# МАТЕМАТИЧЕСКАЯ МОДЕЛЬ РЕФЛЕКТОМЕТРА
# ============================================================

def calculate_reflectogram(params):
    """
    Основная вычислительная функция.
    Реализует кусочно-заданную математическую модель рефлектограммы.

    Вход:
        params — словарь параметров рефлектометра и волоконного тракта

    Выход:
        distance — массив расстояний (км)
        logF     — массив значений сигнала в дБ
    """

    # --- Параметры рефлектометра ---
    P0 = params['P0']          # мощность импульса, Вт
    tu = params['tu']          # длительность импульса, с
    Vd = params['Vd']          # скорость света в волокне, км/с
    SMR = params['SMR']        # коэффициент ФПУ, В/Вт
    K = params['K']            # усиление

    # --- Коэффициенты отражения ---
    R1 = params['R1']          # передний торец
    R2 = params['R2']          # сварка
    R3 = params['R3']          # задний торец

    # --- Параметры сварки ---
    kps = params['kps']        # коэффициент пропускания сварки
    welded = params['welded']  # признак наличия сварки

    # --- Параметры волокон ---
    L1 = params['L1']          # длина ВС1, км
    L2 = params['L2']          # длина ВС2, км
    AL1 = params['AL1']        # затухание ВС1, 1/км
    AL2 = params['AL2']        # затухание ВС2, 1/км
    AS1 = params['AS1']        # обратное рассеяние ВС1
    AS2 = params['AS2']        # обратное рассеяние ВС2

    # --- Параметры шума ---
    sko = params['sko']        # СКО шума ФПУ
    N = params['N']            # число накоплений

    # ========================================================
    # ВРЕМЕННЫЕ ГРАНИЦЫ УЧАСТКОВ РЕФЛЕКТОГРАММЫ
    # ========================================================

    tt1 = 2 * L1 / Vd - tu / 2       # конец первого волокна
    tt2 = tt1 + 2 * L2 / Vd          # конец второго волокна

    # Временная сетка
    dt = tu / 10
    t_max = tt2 + 5 * tu
    t = np.arange(0, t_max, dt)

    # Массив сигнала
    F = np.zeros_like(t)

    # ========================================================
    # РАСЧЁТ СИГНАЛА ПО УЧАСТКАМ
    # ========================================================

    for i, ti in enumerate(t):

        # --- Участок 1: отражение от переднего торца ---
        if ti <= tu:
            Fi = -P0 * (R1 + AS1 * Vd * tu * ti)

        # --- Участок 2: первое волокно ---
        elif ti <= tt1:
            Fi = -P0 * (
                R1 * np.exp(-3 * (ti - tu) / tu) +
                (1 - R1) * AS1 * Vd * tu * np.exp(-AL1 * Vd * ti)
            )

        # --- Участки 3–6 существуют только при наличии сварки ---
        elif welded:

            # --- Участок 3: зона сварки ---
            if ti <= tt1 + tu:
                Fi = -P0 * (
                    R1 * np.exp(-3 * (ti - tu) / tu) +
                    R2 * (1 - R1) * np.exp(-AL1 * Vd * tt1) +
                    (1 - R1) * Vd * tu * np.exp(-AL1 * Vd * tt1) *
                    (AS1 * (1 - (ti - tt1) / tu) +
                     AS2 * kps * (1 - R2) * (ti - tt1) / tu)
                )

            # --- Участок 4: второе волокно ---
            elif ti <= tt2:
                Fi = -P0 * (
                    R1 * np.exp(-3 * (ti - tu) / tu) +
                    R2 * (1 - R1) * np.exp(-AL1 * Vd * tt1)
                    * np.exp(-3 * (ti - tt1) / tu) +
                    kps * (1 - R1) * (1 - R2) * AS2 * Vd * tu
                    * np.exp(-AL1 * Vd * tt1)
                    * np.exp(-AL2 * Vd * (ti - tt1))
                )

            # --- Участок 5: отражение от заднего торца ---
            elif ti <= tt2 + tu:
                Fi = -P0 * (
                    R1 * np.exp(-3 * (ti - tu) / tu) +
                    R3 * (1 - R1) * (1 - R2)
                    * np.exp(-AL1 * Vd * tt1)
                    * np.exp(-AL2 * Vd * (tt2 - tt1))
                )

            # --- Участок 6: спад и шум ---
            else:
                Fi = -P0 * R1 * np.exp(-3 * (ti - tu) / tu)

        # --- Нет сварки: только одно волокно ---
        else:
            Fi = -P0 * R1 * np.exp(-3 * (ti - tu) / tu)

        # Усиление и преобразование ФПУ
        F[i] = K * SMR * Fi

    # ========================================================
    # ДОБАВЛЕНИЕ ШУМА ФПУ
    # ========================================================

    noise = np.random.normal(0, sko / np.sqrt(N), size=len(t))
    F_noisy = F + noise

    # ========================================================
    # ЛОГАРИФМИЧЕСКИЙ МАСШТАБ
    # ========================================================

    # Защита от некорректных значений (log10 от нуля и отрицательных аргументов)
    eps = 1e-15  # малое положительное число
    logF = np.where(
        F_noisy < -eps,
        5 * np.log10(np.maximum(-F_noisy, eps) / 5),
        -60
    )

    # Пересчёт времени в расстояние
    distance = Vd * t / 2

    # ========================================================
    # ФИЗИЧЕСКИ КОРРЕКТНЫЙ ШУМОВОЙ ХВОСТ (как в методичке)
    # ========================================================

    # расстояние заднего торца
    dist_end = L1 + (L2 if welded else 0)

    # индекс конца трассы
    idx = np.where(distance >= dist_end)[0]
    if len(idx) > 0:
        end_idx = idx[0]

        # шумовой пол ФПУ (в дБ)
        noise_floor = -28 + np.random.normal(0, 2, len(logF) - end_idx)

        # --- Длина шумового хвоста (км) ---
        tail_length = 0.15 * dist_end   # 15% длины трассы

        # шаг по расстоянию
        dx = distance[1] - distance[0]

        # расстояния шумового хвоста
        tail_dist = np.arange(
            distance[end_idx],
            distance[end_idx] + tail_length,
            dx
        )

        # шумовой уровень ФПУ
        tail_noise = -28 + np.random.normal(0, 2, len(tail_dist))

        # обрезаем основной сигнал
        distance = distance[:end_idx]
        logF = logF[:end_idx]

        # склеиваем с хвостом
        distance = np.concatenate([distance, tail_dist])
        logF = np.concatenate([logF, tail_noise])

    return distance, logF

# ============================================================
# ГРАФИЧЕСКИЙ ИНТЕРФЕЙС ПОЛЬЗОВАТЕЛЯ
# ============================================================

class OTDRApp(tk.Tk):
    """
    Главное окно виртуального лабораторного стенда.
    """

    def __init__(self):
        super().__init__()
        self.title("Виртуальный лабораторный стенд ОР")
        self.geometry("1200x750")

        # ----------------------------------------------------
        # НАЧАЛЬНЫЕ ПАРАМЕТРЫ
        # ----------------------------------------------------

        self.params = {
            'P0': 5e-3,
            'tu': 100e-9,
            'Vd': 1.5e5,
            'SMR': 1.5e7,
            'K': 1,
            'R1': 0.04,
            'R2': 3e-6,
            'R3': 0.04,
            'kps': 0.9,
            'L1': 1.5,
            'L2': 2.0,
            'AL1': 0.46,
            'AL2': 0.9,
            'AS1': 0.46 * 4e-4,
            'AS2': 0.9 * 4e-4,
            'sko': 8e-3,
            'N': 20000,
            'welded': True
        }
        self.P0_var = tk.DoubleVar(value=self.params['P0'])
        self.tu_var = tk.DoubleVar(value=self.params['tu'])
        self.K_var = tk.DoubleVar(value=self.params['K'])
        self.SMR_var = tk.DoubleVar(value=self.params['SMR'])
        self.noise_var = tk.DoubleVar(value=self.params['sko'])
        self.N_var = tk.IntVar(value=self.params['N'])

        self.create_widgets()
        self.update_plot()

    # --------------------------------------------------------
    # СОЗДАНИЕ ЭЛЕМЕНТОВ ИНТЕРФЕЙСА
    # --------------------------------------------------------

    def create_widgets(self):
        control = ttk.Frame(self)
        control.pack(side=tk.LEFT, fill=tk.Y, padx=10)

        # ================= РЕЖИМ ПОДКЛЮЧЕНИЯ =================
        ttk.Label(control, text="Режим ПОДКЛЮЧЕНИЕ").pack(pady=5)
        self.conn_mode = tk.StringVar(value="ВС1+ВС2")

        ttk.Radiobutton(control, text="ВС1 + ВС2",
                        variable=self.conn_mode, value="ВС1+ВС2",
                        command=self.update_plot).pack(anchor='w')
        ttk.Radiobutton(control, text="ВС2 + ВС1",
                        variable=self.conn_mode, value="ВС2+ВС1",
                        command=self.update_plot).pack(anchor='w')
        ttk.Radiobutton(control, text="Нет подключения",
                        variable=self.conn_mode, value="NONE",
                        command=self.update_plot).pack(anchor='w')

        ttk.Separator(control, orient='horizontal').pack(fill='x', pady=8)

        # ================= РЕЖИМ СВАРКИ =================
        ttk.Label(control, text="Режим СВАРКИ").pack(pady=5)
        self.weld_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(control, text="Сварка включена",
                        variable=self.weld_var,
                        command=self.toggle_weld).pack(anchor='w')

        ttk.Separator(control, orient='horizontal').pack(fill='x', pady=8)

        ttk.Button(control, text="Снять рефлектограмму",
                   command=self.update_plot).pack(pady=10)
        
        param_frame = ttk.LabelFrame(control, text="Параметры рефлектометра")
        param_frame.pack(fill="x", pady=10)
        
        def add_param(label, var):
            row = ttk.Frame(param_frame)
            row.pack(fill="x", pady=2)
            ttk.Label(row, text=label, width=18).pack(side="left")
            ttk.Entry(row, textvariable=var, width=10).pack(side="right")

        add_param("P₀, Вт", self.P0_var)
        add_param("tᵤ, с", self.tu_var)
        add_param("K", self.K_var)
        add_param("SMR, В/Вт", self.SMR_var)
        add_param("Шум ФПУ", self.noise_var)
        add_param("Накопление N", self.N_var)

        ttk.Button(
            param_frame,
            text="Применить параметры",
            command=self.apply_otdr_params
            ).pack(pady=5)


        # Метка для курсоров
        self.cursor_info = ttk.Label(
            control,
            text="Курсоры не установлены",
            justify="left"
        )
        self.cursor_info.pack(pady=10)

        # График
        fig, self.ax = plt.subplots(figsize=(8, 6))
        self.ax.set_xlabel("Расстояние, км")
        self.ax.set_ylabel("Уровень сигнала, дБ")
        self.ax.set_ylim(-60, 5)
        self.ax.grid(True)

        self.canvas = FigureCanvasTkAgg(fig, master=self)
        self.canvas.get_tk_widget().pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

    # --------------------------------------------------------
    # ОБНОВЛЕНИЕ СОСТОЯНИЯ СВАРКИ
    # --------------------------------------------------------

    def toggle_weld(self):
        self.params['welded'] = self.weld_var.get()
        self.update_plot()

    # --------------------------------------------------------
    # ПОСТРОЕНИЕ РЕФЛЕКТОГРАММЫ
    # --------------------------------------------------------

    def update_plot(self):
        # Получение параметров
        params = self.params.copy()

        # ===== РЕЖИМ ПОДКЛЮЧЕНИЯ =====
        mode = self.conn_mode.get()

        if mode == "ВС2+ВС1":
            params['L1'], params['L2'] = params['L2'], params['L1']
            params['AL1'], params['AL2'] = params['AL2'], params['AL1']
            params['AS1'], params['AS2'] = params['AS2'], params['AS1']

        elif mode == "NONE":
            # Режим "Нет подключения":
            # отражение от границы ВС / воздух
            p = self.params
            t = np.linspace(0, p['tu'] * 3, 600)
            F = -p['P0'] * p['R1'] * np.exp(-3 * t / p['tu'])
            dist = p['Vd'] * t / 2
            
            logF = 5 * np.log10(np.maximum(-F, 1e-15) / 5)
            
            self.ax.clear()
            self.ax.plot(dist, logF)
            self.ax.set_xlabel("Расстояние, км")
            self.ax.set_ylabel("Уровень сигнала, дБ")

            y_max = 5
            y_min = np.min(logF) - 2
            self.ax.set_ylim(y_min, y_max)
            self.ax.grid(True)
            self.canvas.draw()
            return

        # ===== РЕЖИМ СВАРКИ =====
        params['welded'] = params['welded'] and self.weld_var.get()

        # Расчёт рефлектограммы
        dist, logF = calculate_reflectogram(params)
        self.last_dist, self.last_logF = dist, logF

        # Построение
        self.ax.clear()
        self.ax.plot(dist, logF)
        self.ax.set_xlabel("Расстояние, км")
        self.ax.set_ylabel("Уровень сигнала, дБ")

        y_max = 5
        y_min = np.min(logF) - 2
        self.ax.set_ylim(y_min, y_max)

        # Полная длина тракта
        L_total = max(dist)
        self.ax.grid(True)

        self.enable_cursors()
        self.canvas.draw()


# ============================================================
# КУРСОРЫ И ДОПОЛНИТЕЛЬНЫЕ РЕЖИМЫ
# ============================================================

    def enable_cursors(self):
        """Включение двух курсоров на графике."""
        self.cursor1 = self.ax.axvline(0.5, linestyle='--')
        self.cursor2 = self.ax.axvline(1.0, linestyle='--')
        self.canvas.mpl_connect('button_press_event', self.move_cursor)

    def move_cursor(self, event):
        """Перемещение курсоров мышью и расчёт ΔL и ΔdB."""
        if not event.inaxes:
            return
        if not hasattr(self, 'cursor_toggle'):
            self.cursor_toggle = True
        if self.cursor_toggle:
            self.cursor1.set_xdata([event.xdata])
        else:
            self.cursor2.set_xdata([event.xdata])
        self.cursor_toggle = not self.cursor_toggle
        x1 = self.cursor1.get_xdata()[0]
        x2 = self.cursor2.get_xdata()[0]
        y1 = np.interp(x1, self.last_dist, self.last_logF)
        y2 = np.interp(x2, self.last_dist, self.last_logF)
        self.cursor_info.config(
            text=(
                f"Курсор 1:\n"
                f"  L1 = {x1:.3f} км\n"
                f"  P1 = {y1:.2f} дБ\n\n"
                f"Курсор 2:\n"
                f"  L2 = {x2:.3f} км\n"
                f"  P2 = {y2:.2f} дБ\n\n"
                f"ΔL = {abs(x2 - x1):.3f} км\n"
                f"ΔP = {abs(y2 - y1):.2f} дБ"
            )
        )
        self.canvas.draw_idle()
    
    def apply_otdr_params(self):
        """Применение параметров рефлектометра из GUI"""
        self.params['P0'] = self.P0_var.get()
        self.params['tu'] = self.tu_var.get()
        self.params['K'] = self.K_var.get()
        self.params['SMR'] = self.SMR_var.get()
        self.params['sko'] = self.noise_var.get()
        self.params['N'] = max(1, self.N_var.get())  

        self.update_plot()


# ============================================================
# ЗАПУСК ПРОГРАММЫ
# ============================================================

if __name__ == '__main__':
    app = OTDRApp()
    app.mainloop()
