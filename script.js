    // Глобальные переменные
        let cursor1X = 0.5;
        let cursor2X = 1.0;
        let currentDistances = [];
        let currentSignals = [];
        let currentMode = 'both';
        let cursorToggle = true;

        // Генерация нормального распределения
        function gaussianRandom(mean=0, stdev=1) {
            let u = 1 - Math.random();
            let v = Math.random();
            let z = Math.sqrt(-2.0 * Math.log(u)) * Math.cos(2.0 * Math.PI * v);
            return z * stdev + mean;
        }

        // Основная функция расчета рефлектограммы
        function calculateReflectogram(params) {
            const P0 = params.P0;
            const tu = params.tu;
            const Vd = params.Vd;
            const SMR = params.SMR;
            const K = params.K;
            const R1 = params.R1;
            const R2 = params.R2;
            const R3 = params.R3;
            const kps = params.kps;
            const welded = params.welded;
            const L1 = params.L1;
            const L2 = params.L2;
            const AL1 = params.AL1;
            const AL2 = params.AL2;
            const AS1 = params.AS1;
            const AS2 = params.AS2;
            const sko = params.sko;
            const N = params.N;

            // Временные границы
            const tt1 = 2 * L1 / Vd - tu / 2;
            const tt2 = tt1 + 2 * L2 / Vd;

            // Временная сетка
            const dt = tu / 10;
            const t_max = tt2 + 5 * tu;
            const t = [];
            for (let ti = 0; ti < t_max; ti += dt) {
                t.push(ti);
            }

            // Массив сигнала
            let F = new Array(t.length).fill(0);

            // Расчёт сигнала по участкам
            for (let i = 0; i < t.length; i++) {
                const ti = t[i];
                let Fi;

                // Участок 1: отражение от переднего торца
                if (ti <= tu) {
                    Fi = -P0 * (R1 + AS1 * Vd * tu * ti);
                }
                // Участок 2: первое волокно
                else if (ti <= tt1) {
                    Fi = -P0 * (
                        R1 * Math.exp(-3 * (ti - tu) / tu) +
                        (1 - R1) * AS1 * Vd * tu * Math.exp(-AL1 * Vd * ti)
                    );
                }
                // Участки 3-6 при наличии сварки
                else if (welded) {
                    // Участок 3: зона сварки
                    if (ti <= tt1 + tu) {
                        Fi = -P0 * (
                            R1 * Math.exp(-3 * (ti - tu) / tu) +
                            R2 * (1 - R1) * Math.exp(-AL1 * Vd * tt1) +
                            (1 - R1) * Vd * tu * Math.exp(-AL1 * Vd * tt1) *
                            (AS1 * (1 - (ti - tt1) / tu) +
                             AS2 * kps * (1 - R2) * (ti - tt1) / tu)
                        );
                    }
                    // Участок 4: второе волокно
                    else if (ti <= tt2) {
                        Fi = -P0 * (
                            R1 * Math.exp(-3 * (ti - tu) / tu) +
                            R2 * (1 - R1) * Math.exp(-AL1 * Vd * tt1) *
                            Math.exp(-3 * (ti - tt1) / tu) +
                            kps * (1 - R1) * (1 - R2) * AS2 * Vd * tu *
                            Math.exp(-AL1 * Vd * tt1) *
                            Math.exp(-AL2 * Vd * (ti - tt1))
                        );
                    }
                    // Участок 5: отражение от заднего торца
                    else if (ti <= tt2 + tu) {
                        Fi = -P0 * (
                            R1 * Math.exp(-3 * (ti - tu) / tu) +
                            R3 * (1 - R1) * (1 - R2) *
                            Math.exp(-AL1 * Vd * tt1) *
                            Math.exp(-AL2 * Vd * (tt2 - tt1))
                        );
                    }
                    // Участок 6: спад и шум
                    else {
                        Fi = -P0 * R1 * Math.exp(-3 * (ti - tu) / tu);
                    }
                }
                // Нет сварки: только одно волокно
                else {
                    Fi = -P0 * R1 * Math.exp(-3 * (ti - tu) / tu);
                }

                // Усиление и преобразование ФПУ
                F[i] = K * SMR * Fi;
            }

            // Добавление шума ФПУ
            const noiseStd = sko / Math.sqrt(N);
            let F_noisy = new Array(F.length);
            for (let i = 0; i < F.length; i++) {
                const noise = gaussianRandom(0, noiseStd);
                F_noisy[i] = F[i] + noise;
            }

            // Логарифмический масштаб
            const eps = 1e-15;
            let logF = new Array(F_noisy.length);
            for (let i = 0; i < F_noisy.length; i++) {
                if (F_noisy[i] < -eps) {
                    logF[i] = 5 * Math.log10(Math.max(-F_noisy[i], eps) / 5);
                } else {
                    logF[i] = -60;
                }
            }

            // Пересчёт времени в расстояние
            let distance = new Array(t.length);
            for (let i = 0; i < t.length; i++) {
                distance[i] = Vd * t[i] / 2;
            }

            // Шумовой хвост (как в методичке)
            const dist_end = L1 + (welded ? L2 : 0);
            let end_idx = -1;
            for (let i = 0; i < distance.length; i++) {
                if (distance[i] >= dist_end) {
                    end_idx = i;
                    break;
                }
            }

            if (end_idx > 0) {
                // Длина шумового хвоста (км) - 15% длины трассы
                const tail_length = 0.15 * dist_end;
                const dx = distance[1] - distance[0];

                // Генерация расстояний для хвоста
                const tail_dist = [];
                for (let d = distance[end_idx]; d < distance[end_idx] + tail_length; d += dx) {
                    tail_dist.push(d);
                }

                // Шумовой уровень ФПУ
                const tail_noise = new Array(tail_dist.length);
                for (let i = 0; i < tail_dist.length; i++) {
                    tail_noise[i] = -28 + gaussianRandom(0, 2);
                }

                // Обрезаем основной сигнал
                distance = distance.slice(0, end_idx);
                logF = logF.slice(0, end_idx);

                // Склеиваем с хвостом
                distance = distance.concat(tail_dist);
                logF = logF.concat(tail_noise);
            }

            return { distance, logF };
        }

        // Инициализация
        document.addEventListener('DOMContentLoaded', function () {
            updateAllValues();
            generatePlot();
            setupModeButtons();
            setupSliders();
        });

        function setupModeButtons() {
            const buttons = document.querySelectorAll('.mode-btn');
            buttons.forEach(btn => {
                btn.addEventListener('click', function () {
                    buttons.forEach(b => b.classList.remove('active'));
                    this.classList.add('active');
                    currentMode = this.dataset.mode;
                    generatePlot();
                });
            });
        }

        function setupSliders() {
            const sliders = document.querySelectorAll('input[type="range"]');
            sliders.forEach(slider => {
                slider.addEventListener('input', updateAllValues);
            });
        }

        // Обновление значений параметров
        function updateAllValues() {
            // Преобразование единиц измерения
            const P0 = parseFloat(document.getElementById('P0').value) / 1000; // мВт -> Вт
            const tu = parseFloat(document.getElementById('tu').value) * 1e-9; // нс -> с
            const K = parseFloat(document.getElementById('K').value);
            const SMR = parseFloat(document.getElementById('SMR').value);
            
            const L1 = parseFloat(document.getElementById('L1').value);
            const AL1 = parseFloat(document.getElementById('AL1').value);
            const R1 = parseFloat(document.getElementById('R1').value);
            
            const L2 = parseFloat(document.getElementById('L2').value);
            const AL2 = parseFloat(document.getElementById('AL2').value);
            const R2 = parseFloat(document.getElementById('R2').value);
            
            const kps = parseFloat(document.getElementById('kps').value);
            const sko = parseFloat(document.getElementById('sko').value);
            const N = parseInt(document.getElementById('N').value);

            // Расчет обратного рассеяния
            const AS1 = AL1 * 4e-4;
            const AS2 = AL2 * 4e-4;

            // Обновление отображаемых значений
            document.getElementById('P0_val').textContent = (P0 * 1000).toFixed(1) + ' мВт';
            document.getElementById('tu_val').textContent = (tu * 1e9).toFixed(0) + ' нс';
            document.getElementById('K_val').textContent = K.toExponential(1);
            document.getElementById('SMR_val').textContent = SMR.toFixed(1);

            document.getElementById('L1_val').textContent = L1.toFixed(1) + ' км';
            document.getElementById('AL1_val').textContent = AL1.toFixed(2) + ' дБ/км';
            document.getElementById('R1_val').textContent = R1.toFixed(3);

            document.getElementById('L2_val').textContent = L2.toFixed(1) + ' км';
            document.getElementById('AL2_val').textContent = AL2.toFixed(2) + ' дБ/км';
            document.getElementById('R2_val').textContent = R2.toFixed(5);

            document.getElementById('kps_val').textContent = kps.toFixed(2);
            document.getElementById('sko_val').textContent = sko.toFixed(3);
            document.getElementById('N_val').textContent = N;

            document.getElementById('AS1_val').textContent = AS1.toExponential(2);
            document.getElementById('AS2_val').textContent = AS2.toExponential(2);
        }

        // Генерация рефлектограммы
        function generateReflectogram() {
            // Сбор параметров
            const params = {
                P0: parseFloat(document.getElementById('P0').value) / 1000, // Вт
                tu: parseFloat(document.getElementById('tu').value) * 1e-9, // с
                Vd: 1.5e5, // км/с
                SMR: parseFloat(document.getElementById('SMR').value),
                K: parseFloat(document.getElementById('K').value),
                R1: parseFloat(document.getElementById('R1').value),
                R2: parseFloat(document.getElementById('R2').value),
                R3: 0.04, // задний торец
                kps: parseFloat(document.getElementById('kps').value),
                welded: document.getElementById('welded').checked,
                L1: parseFloat(document.getElementById('L1').value),
                L2: parseFloat(document.getElementById('L2').value),
                AL1: parseFloat(document.getElementById('AL1').value),
                AL2: parseFloat(document.getElementById('AL2').value),
                AS1: parseFloat(document.getElementById('AL1').value) * 4e-4,
                AS2: parseFloat(document.getElementById('AL2').value) * 4e-4,
                sko: parseFloat(document.getElementById('sko').value),
                N: parseInt(document.getElementById('N').value)
            };

            // Обработка режимов
            if (currentMode === 'reverse') {
                // Меняем местами параметры волокон
                [params.L1, params.L2] = [params.L2, params.L1];
                [params.AL1, params.AL2] = [params.AL2, params.AL1];
                [params.AS1, params.AS2] = [params.AS2, params.AS1];
            } else if (currentMode === 'none') {
                // Режим "Нет подключения"
                params.welded = false;
                params.L2 = 0;
                
                // Генерация простого сигнала отражения
                const t = [];
                const step = params.tu * 3 / 600;
                for (let i = 0; i < 600; i++) {
                    t.push(i * step);
                }
                
                const F = t.map(ti => -params.P0 * params.R1 * Math.exp(-3 * ti / params.tu));
                const distance = t.map(ti => params.Vd * ti / 2);
                const logF = F.map(Fi => {
                    if (Fi < -1e-15) {
                        return 5 * Math.log10(Math.max(-Fi, 1e-15) / 5);
                    } else {
                        return -60;
                    }
                });
                
                return { distance, logF };
            }

            return calculateReflectogram(params);
        }

        // Построение графика
        function generatePlot() {
            updateAllValues();

            const result = generateReflectogram();
            currentDistances = result.distance;
            currentSignals = result.logF;

            // Расчет общих параметров для информационной панели
            const L1 = parseFloat(document.getElementById('L1').value);
            const L2 = parseFloat(document.getElementById('L2').value);
            const AL1 = parseFloat(document.getElementById('AL1').value);
            const AL2 = parseFloat(document.getElementById('AL2').value);
            const kps = parseFloat(document.getElementById('kps').value);
            const welded = document.getElementById('welded').checked;
            
            let totalLength = L1;
            let totalAttenuation = AL1 * L1;
            
            if (welded && currentMode !== 'none') {
                totalLength += L2;
                totalAttenuation += AL2 * L2;
            }
            
            const spliceLoss = welded ? -10 * Math.log10(kps) : 0;
            const endPower = currentSignals.length > 0 ? Math.min(...currentSignals.slice(-50)) : -60;

            document.getElementById('totalLength').textContent = totalLength.toFixed(2) + ' км';
            document.getElementById('totalAttenuation').textContent = totalAttenuation.toFixed(2) + ' дБ';
            document.getElementById('spliceLoss').textContent = spliceLoss.toFixed(2) + ' дБ';
            document.getElementById('endPower').textContent = endPower.toFixed(1) + ' дБ';

            // Определяем диапазон оси Y
            const yMin = currentSignals.length > 0 ? Math.min(-40, Math.min(...currentSignals) - 2) : -40;
            const yMax = 5;

            const trace = {
                x: currentDistances,
                y: currentSignals,
                mode: 'lines',
                name: 'Рефлектограмма',
                line: {
                    color: '#3949ab',
                    width: 3,
                    shape: 'spline'
                },
                fill: 'tozeroy',
                fillcolor: 'rgba(57, 73, 171, 0.1)'
            };

            const layout = {
                title: {
                    text: 'Рефлектограмма волоконно-оптического тракта',
                    font: { size: 20, color: '#1a237e' }
                },
                xaxis: {
                    title: 'Расстояние, км',
                    gridcolor: '#e0e0e0',
                    zerolinecolor: '#e0e0e0',
                    range: [0, Math.max(...currentDistances) * 1.1]
                },
                yaxis: {
                    title: 'Уровень сигнала, дБ',
                    gridcolor: '#e0e0e0',
                    zerolinecolor: '#e0e0e0',
                    range: [yMin, yMax],
                    autorange: false
                },
                plot_bgcolor: '#ffffff',
                paper_bgcolor: '#ffffff',
                showlegend: false,
                hovermode: 'closest'
            };

            const config = {
                responsive: true,
                displayModeBar: true,
                modeBarButtonsToRemove: ['pan2d', 'lasso2d', 'select2d'],
                displaylogo: false
            };

            Plotly.newPlot('plot', [trace], layout, config).then(function () {
                // Добавляем обработчик кликов на график
                document.getElementById('plot').on('plotly_click', function (data) {
                    if (data.points && data.points[0]) {
                        const x = data.points[0].x;
                        const y = data.points[0].y;

                        if (cursorToggle) {
                            cursor1X = x;
                            document.getElementById('cursor1_L').textContent = x.toFixed(3);
                            document.getElementById('cursor1_P').textContent = y.toFixed(2);
                        } else {
                            cursor2X = x;
                            document.getElementById('cursor2_L').textContent = x.toFixed(3);
                            document.getElementById('cursor2_P').textContent = y.toFixed(2);
                        }
                        cursorToggle = !cursorToggle;

                        updateCursors();
                        updateMeasurements();
                    }
                });
            });

            updateCursors();
            updateMeasurements();
        }

        // Обновление положения курсоров
        function updateCursors() {
            const plotWidth = document.querySelector('.plot-container').offsetWidth;
            const maxDist = Math.max(...currentDistances);

            if (maxDist > 0) {
                const cursor1Pos = (cursor1X / maxDist) * 100;
                const cursor2Pos = (cursor2X / maxDist) * 100;

                document.getElementById('cursor1_line').style.left = `${cursor1Pos}%`;
                document.getElementById('cursor2_line').style.left = `${cursor2Pos}%`;
            }
        }

        // Обновление измерений
        function updateMeasurements() {
            const L1 = parseFloat(document.getElementById('cursor1_L').textContent);
            const L2 = parseFloat(document.getElementById('cursor2_L').textContent);
            const P1 = parseFloat(document.getElementById('cursor1_P').textContent);
            const P2 = parseFloat(document.getElementById('cursor2_P').textContent);

            const deltaL = Math.abs(L2 - L1);
            const deltaP = Math.abs(P2 - P1);

            document.getElementById('deltaL').textContent = deltaL.toFixed(3) + ' км';
            document.getElementById('deltaP').textContent = deltaP.toFixed(2) + ' дБ';
        }

        // Сохранение данных в CSV
        function saveData() {
            let csvContent = "data:text/csv;charset=utf-8,";
            csvContent += "Расстояние (км);Уровень сигнала (дБ)\n";

            for (let i = 0; i < currentDistances.length; i++) {
                csvContent += currentDistances[i].toFixed(4) + ";" + currentSignals[i].toFixed(3) + "\n";
            }

            const encodedUri = encodeURI(csvContent);
            const link = document.createElement("a");
            link.setAttribute("href", encodedUri);
            link.setAttribute("download", "reflectogram_data.csv");
            document.body.appendChild(link);

            link.click();
            document.body.removeChild(link);

            showNotification('Данные успешно сохранены в файл reflectogram_data.csv');
        }

        // Всплывающее уведомление
        function showNotification(message) {
            const notification = document.createElement('div');
            notification.style.cssText = `
                position: fixed;
                top: 20px;
                right: 20px;
                background: #43a047;
                color: white;
                padding: 15px 20px;
                border-radius: 8px;
                box-shadow: 0 4px 12px rgba(0,0,0,0.15);
                z-index: 1000;
                animation: slideIn 0.3s ease-out;
            `;

            notification.innerHTML = `
                <i class="fas fa-check-circle" style="margin-right: 10px;"></i>
                ${message}
            `;

            document.body.appendChild(notification);

            setTimeout(() => {
                notification.style.animation = 'slideOut 0.3s ease-out';
                setTimeout(() => {
                    document.body.removeChild(notification);
                }, 300);
            }, 3000);
        }

        // Добавляем стили для анимаций
        const style = document.createElement('style');
        style.textContent = `
            @keyframes slideIn {
                from { transform: translateX(100%); opacity: 0; }
                to { transform: translateX(0); opacity: 1; }
            }
            @keyframes slideOut {
                from { transform: translateX(0); opacity: 1; }
                to { transform: translateX(100%); opacity: 0; }
            }
        `;
        document.head.appendChild(style);

        // Начальные значения для курсоров
        document.getElementById('cursor1_L').textContent = cursor1X.toFixed(2);
        document.getElementById('cursor2_L').textContent = cursor2X.toFixed(2);
        document.getElementById('cursor1_P').textContent = '-25.0';
        document.getElementById('cursor2_P').textContent = '-28.5';
        updateMeasurements();