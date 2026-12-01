function czesc_3
    format long;
    clc; close all;

    % Parametry bazowe
    A  = 0.0109;
    mb = 0.2;
    mw = 2.5;
    cb = 3.85;
    cw = 4.1813;
    T0 = [1200; 25];
    interval = [0, 5];
    dt = 0.001;

    dT_tab = [-1500, -1000, -300, -50, -1, 1, 20, 50, 200, 400, 1000, 2000];
    h_tab  = [178, 176, 168, 161, 160, 160, 160.2, 161, 165, 168, 174, 179];
    [dT_rown, h_rown] = generuj_wezly_rownoodlegle(dT_tab, h_tab, 50);

    % Definicja 4 modeli wspolczynnika h
    h_const  = 160;
    h_newton = @(dT) interp_newton(dT_tab, h_tab, dT);
    h_approx = @(dT) approx(dT_tab, h_tab, 5, dT);
    h_spline = @(dT) splajn(dT_rown, h_rown, dT);

    modele_h = {h_const, h_newton, h_approx, h_spline};
    nazwy    = {'Stale h=160', 'Newton', 'MNK (m=5)', 'Splajn'};

    % Symulacja bazowa dla 4 modeli
    Tb_all = cell(1, 4);
    Tw_all = cell(1, 4);

    for k = 1:4
        [t, Tb_all{k}, Tw_all{k}] = symulator( ...
            modele_h{k}, A, mb, mw, cb, cw, T0, interval, dt);
    end

    % Porownanie (srednia i maksymalna roznica dla Tb(t))
    M_mean = zeros(4, 4);
    M_max  = zeros(4, 4);

    for i = 1:4
        for j = 1:4
            diff_Tb = abs(Tb_all{i} - Tb_all{j});
            M_mean(i, j) = mean(diff_Tb);
            M_max(i, j)  = max(diff_Tb);
        end
    end

    fprintf('SREDNIA ROZNICA |Tb_i - Tb_j| [st.C]\n');
    fprintf('%14s %14s %14s %14s %14s\n', '', nazwy{:});
    for i = 1:4
        fprintf(['%14s %14.4f %14.4f ' ...
            '%14.4f %14.4f\n'], nazwy{i}, M_mean(i, :));
    end

    fprintf('\nMAKSYMALNA ROZNICA |Tb_i - Tb_j| [st.C]\n');
    fprintf('%14s %14s %14s %14s %14s\n', '', nazwy{:});
    for i = 1:4
        fprintf(['%14s %14.4f %14.4f ' ...
            '%14.4f %14.4f\n'], nazwy{i}, M_max(i, :));
    end


    % Wykres 1 Porownanie przebiegow Tb(t) i Tw(t)
    figure('Name', ['Czesc 3 - Porownanie 4 modeli h ' ...
        '(Tb)'], 'Position', [100, 100, 1050, 450]);

    subplot(1, 2, 1);
    hold on; box on; grid on;
    style = {'k--', 'r-', 'b-', 'g-'};

    for k = 1:4
        plot(t, Tb_all{k}, style{k}, ...
            'LineWidth', 1.4, 'DisplayName', nazwy{k});
    end

    xlabel('t [s]'); ylabel('T_b [^\circC]');
    title('Temperatura preta T_b(t) - pelny zakres');
    ylim([0, 1250]);
    legend('Location', 'northeast');
    hold off;

    subplot(1, 2, 2);
    hold on; box on; grid on;

    for k = 1:4
        plot(t, Tb_all{k}, style{k}, ...
            'LineWidth', 1.4, 'DisplayName', nazwy{k});
    end

    xlabel('t [s]'); ylabel('T_b [^\circC]');
    title('Zblizenie na faze dynamiczna (t \in [0.2, 2.0] s)');
    xlim([0.2, 2.0]); ylim([100, 800]);
    legend('Location', 'northeast');
    hold off;

    % Porownanie dla Tw(t)
    M_mean_Tw = zeros(4, 4);
    M_max_Tw  = zeros(4, 4);
    for i = 1:4
        for j = 1:4
            diff_Tw = abs(Tw_all{i} - Tw_all{j});
            M_mean_Tw(i, j) = mean(diff_Tw);
            M_max_Tw(i, j)  = max(diff_Tw);
        end
    end

    fprintf('\nSREDNIA ROZNICA |Tw_i - Tw_j| [st.C]\n');
    fprintf('%14s %14s %14s %14s %14s\n', '', nazwy{:});
    for i = 1:4
        fprintf(['%14s %14.4f %14.4f' ...
            ' %14.4f %14.4f\n'], nazwy{i}, M_mean_Tw(i, :));
    end

    % Wykres dla Tw(t)
    figure('Name', ['Czesc 3 - ' ...
        'Porownanie 4 modeli h (Tw)'], 'Position', [150, 150, 1050, 450]);
    subplot(1, 2, 1);
    hold on; box on; grid on;

    for k = 1:4
        plot(t, Tw_all{k}, style{k}, ...
            'LineWidth', 1.4, 'DisplayName', nazwy{k});
    end

    xlabel('t [s]'); ylabel('T_w [^\circC]');
    title('Temperatura oleju T_w(t) - pelny zakres');
    ylim([20, 120]);
    legend('Location', 'southeast');
    hold off;

    subplot(1, 2, 2);
    hold on; box on; grid on;

    for k = 1:4
        plot(t, Tw_all{k}, style{k}, ...
            'LineWidth', 1.4, 'DisplayName', nazwy{k});
    end

    xlabel('t [s]'); ylabel('T_w [^\circC]');
    title('Zblizenie na faze dynamiczna T_w(t)');
    xlim([0.2, 2.0]); ylim([50, 110]);
    legend('Location', 'southeast');
    hold off;

    % Walidacja z tabelą z eskperymentu (STALE h vs MNK m=5 vs SPLAJN)
    % Kolumny: [Tb0, Tw0, mw, t_odcz, Tb_eks, Tw_eks]
    pomiary = [
        1200, 25,  2.5, 3, 107.7, 105.1;
         800, 25,  2.5, 3,  79.1,  78.0;
        1100, 70,  2.5, 3, 142.1, 139.1;
        1200, 25,  2.5, 5, 105.7, 105.5;
         800, 25,  2.5, 5,  78.2,  78.1;
        1100, 70,  2.5, 2, 150.1, 138.2;
        1100, 70,  5.0, 2, 116.6, 105.1;
        1100, 70, 10.0, 2,  99.1,  88.1;
        1100, 70,  2.5, 4, 141.2, 139.8;
        1100, 70,  2.5, 5, 140.9, 140.1
    ];

    fprintf(['\nWALIDACJA Z POMIARAMI: ' ...
        'STALE h vs MNK (m=5) vs SPLAJN\n']);
    fprintf(['Nr | Tb_eks | h=160 (err)     ' ...
        '| MNK m=5 (err)   | Splajn (err)\n']);
    err_const = zeros(10, 1);
    err_mnk   = zeros(10, 1);
    err_spl   = zeros(10, 1);

    for p = 1:size(pomiary, 1)
        Tb0_p = pomiary(p, 1); Tw0_p = pomiary(p, 2); mw_p = pomiary(p, 3);
        t_p   = pomiary(p, 4); Tb_eks = pomiary(p, 5);
        idx   = round(t_p / dt) + 1;
        Tw_eks = pomiary(p, 6);

        
        [~, Tb_c, Tw_c] = symulator(h_const, ...
            A, mb, mw_p, cb, cw, [Tb0_p; Tw0_p], [0, 5], dt);
        [~, Tb_m, Tw_m] = symulator(h_approx, ...
            A, mb, mw_p, cb, cw, [Tb0_p; Tw0_p], [0, 5], dt);
        [~, Tb_s, Tw_s] = symulator(h_spline, ...
            A, mb, mw_p, cb, cw, [Tb0_p; Tw0_p], [0, 5], dt);

        
        err_const(p) = abs(Tb_c(idx) - Tb_eks);
        err_mnk(p)   = abs(Tb_m(idx) - Tb_eks);
        err_spl(p)   = abs(Tb_s(idx) - Tb_eks);
        err_const_w(p) = abs(Tw_c(idx) - Tw_eks);
        err_mnk_w(p)   = abs(Tw_m(idx) - Tw_eks);
        err_spl_w(p)   = abs(Tw_s(idx) - Tw_eks);

        fprintf(['%2d | %6.1f | %6.2f (%5.2f) ' ...
            '| %6.2f (%5.2f) | %6.2f (%5.2f)\n'], ...
            p, Tb_eks, Tb_c(idx), err_const(p), ...
            Tb_m(idx), err_mnk(p), Tb_s(idx), err_spl(p));
    end

    fprintf('\nSredni blad |Tb_sym - Tb_eks|:\n');
    fprintf(['  Stale h=160 : %.4f st.C ' ...
        '(Max: %.4f st.C)\n'], mean(err_const), max(err_const));
    fprintf(['  MNK (m=5)   : %.4f st.C ' ...
        '(Max: %.4f st.C)\n'], mean(err_mnk),   max(err_mnk));
    fprintf(['  Splajn      : %.4f st.C ' ...
        '(Max: %.4f st.C)\n'], mean(err_spl),   max(err_spl));
    fprintf('\nSredni blad |Tw_sym - Tw_eks|:\n');
    fprintf(['  Stale h=160 : %.4f st.C ' ...
        '(Max: %.4f st.C)\n'], mean(err_const_w), max(err_const_w));
    fprintf(['  MNK (m=5)   : %.4f st.C ' ...
        '(Max: %.4f st.C)\n'], mean(err_mnk_w),   max(err_mnk_w));
    fprintf(['  Splajn      : %.4f st.C ' ...
        '(Max: %.4f st.C)\n'], mean(err_spl_w),   max(err_spl_w));

    % Wykres roznicowy dla 4 wybranych przypadkow chlodzenia
    przypadki_3 = [
        1200, 25,  2.5;
        800, 25,  2.5;
        1100, 70,  2.5;
        1100, 70, 10.0
        ];

    figure('Name', 'Czesc 3 - Roznica MNK vs stale h dla roznych przypadkow', ...
        'Position', [200, 200, 900, 500]);
    hold on; box on; grid on;
    kolory = lines(size(przypadki_3, 1));

    for i = 1:size(przypadki_3, 1)
        Tb0_i = przypadki_3(i, 1);
        Tw0_i = przypadki_3(i, 2);
        mw_i  = przypadki_3(i, 3);

        [ti, Tb_c, ~] = symulator(h_const,  A, mb, ...
            mw_i, cb, cw, [Tb0_i; Tw0_i], [0, 5], dt);
        [~,  Tb_m, ~] = symulator(h_approx, A, mb, ...
            mw_i, cb, cw, [Tb0_i; Tw0_i], [0, 5], dt);

        diff_i = Tb_m - Tb_c;
        plot(ti, diff_i, 'Color', kolory(i, :), ...
            'LineWidth', 1.5, 'DisplayName', ...
            sprintf(['T_{b0}=%d^\\circC, T_{w0}=%d^\\circC, ' ...
            'm_w=%.1f kg'], Tb0_i, Tw0_i, mw_i));
    end

    yline(0, 'k--', 'HandleVisibility', 'off');
    xlim([0, 3.0]); ylim([-32, 2]);
    xlabel('t [s]', 'FontSize', 13);
    ylabel(['\DeltaT_b(t) = T_b^{MNK}(t) - ' ...
        'zT_b^{stale h=160}(t) [^\circC]', 'FontSize', 13]);
    title(['Wplyw nieliniowosci h(\DeltaT) na ' ...
        'temperature preta dla roznych przypadkow'], 'FontSize', 13);
    legend('Location', 'southeast', 'FontSize', 13);
    hold off;
end

function [x, y] = generuj_wezly_rownoodlegle(x_tab, y_tab, hx)
    x = x_tab(1):hx:x_tab(end);
    y = zeros(size(x));
    for k = 1:length(x)
        xk = x(k);
        i = 1;
        while i < length(x_tab) - 1 && xk > x_tab(i + 1)
            i = i + 1;
        end
        y(k) = y_tab(i) + (y_tab(i + 1) - y_tab(i)) * ...
               (xk - x_tab(i)) / (x_tab(i + 1) - x_tab(i));
    end
end