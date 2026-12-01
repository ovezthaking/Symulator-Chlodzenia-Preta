function czesc_4
    format long;
    clc;

    % Parametry dla Części 4
    A = 0.0109;
    mb = 0.25;
    cb = 0.29;
    cw = 4.1813;

    T0 = [1200; 25];
    dt = 0.001;

    t_cel = 0.7;
    Tb_cel = 125;

    % Aproksymacja
    dT_tab = [-1500, -1000, -300, -50, -1, 1,20, 50, 200, 400, 1000, 2000];
    h_tab  = [178, 176, 168, 161, 160, 160, 160.2, 161, 165, 168, 174, 179];
    h = @(dT) approx(dT_tab, h_tab, 5, dT);

    mw0 = 0.1;
    dmw = 1e-5;
    d = 1e-6;

    f_cel = @(mw_final) oblicz_Tb_koncowe(mw_final, h, A, ...
        mb, cb, cw, T0, t_cel, dt) - Tb_cel;

    [mw_final, historia] = quasi_newton_raphson(f_cel, ...
        mw0, dmw, d);

    fprintf("PRZEBIEG ITERACJI QUASI-NEWTONA-RAPHSONA\n");
    for i = 1:size(historia, 1)
        fprintf("i = %d: mw = %f kg, Tb(0.7s) = %f, st. C, " + ...
            "f(mw) = %e, f(mw + dmw) = %e\n", historia(i, 4), ...
            historia(i, 1), historia(i, 2) + Tb_cel, ...
            historia(i, 2), historia(i, 3));
    end

    fprintf("\nWyznaczona minimalna masa oleju: mw = %.10f kg\n", mw_final);

    % Wykres
    [t, Tb_final, Tw_final] = symulator(h, A, mb, mw_final, cb, ...
        cw, T0, [0, 2], dt);
    
    figure;
    hold on;
    box on;
    grid on;

    plot(t, Tb_final, "LineWidth", 1.4, "DisplayName", "T_b(t) -" + ...
        "temperatura pręta");
    plot(t, Tw_final, "LineWidth", 1.4, "DisplayName", "T_w(t) -" + ...
        "temperatura oleju");
    plot(t_cel, Tb_cel, "o", "DisplayName",sprintf(['Cel: (%.1f s, ' ...
        '%d^\\circC)'], t_cel, Tb_cel) ,"Color", "k", ...
        "MarkerFaceColor", "k");

    legend("Location" ,"northeast", "FontSize", 13);
    xlabel('t [s]'); ylabel('T [^\circC]');
    title(sprintf('Przebieg dla m_w = %.4f kg', mw_final));
    xlim([0, 1.5]); ylim([0, 1250]);
    hold off;

    mw_zakres = linspace(max(0.05, mw_final * 0.4), mw_final * 2.0, 35);
    f_zakres  = zeros(size(mw_zakres));
    for i = 1:length(mw_zakres)
        f_zakres(i) = f_cel(mw_zakres(i));
    end

    figure;
    hold on;
    box on;
    grid on;

    plot(mw_zakres, f_zakres, 'LineWidth', 1.4, 'DisplayName', 'f(m_w) = T_b(0.7s) - 125');
    yline(0, 'k--', 'DisplayName', 'f(m_w) = 0');
    plot(mw_final, 0, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r', ...
        'DisplayName', sprintf('m_w = %.4f kg', mw_final));

    xlabel('m_w [kg]'); ylabel('f(m_w) [^\circC]');
    title('Funkcja celu f(m_w)');
    legend('Location', 'northeast', "FontSize", 13);
    hold off;

    % Analiza wrażliwości
    eps = 0.01;
    Tb_ref = oblicz_Tb_koncowe(mw_final, h, A, mb, cb, cw, T0, t_cel, dt);
    
    Tb_A = oblicz_Tb_koncowe(mw_final, h, A*(1+eps) ...
        , mb, cb, cw, T0, t_cel, dt);
    Tb_mb = oblicz_Tb_koncowe(mw_final, h, A ...
        , mb*(1+eps), cb, cw, T0, t_cel, dt);
    Tb_cb = oblicz_Tb_koncowe(mw_final, h, A ...
        , mb, cb*(1+eps), cw, T0, t_cel, dt);
    Tb_cw = oblicz_Tb_koncowe(mw_final, h, A ...
        , mb, cb, cw*(1+eps), T0, t_cel, dt);
    Tb_mw = oblicz_Tb_koncowe(mw_final*(1+eps), ...
        h, A, mb, cb, cw, T0, t_cel, dt);

    nazwy = ["A"; "mb"; "cb"; "cw"; "mw"];
    Tb_eps = [Tb_A, Tb_mb, Tb_cb, Tb_cw, Tb_mw];

    fprintf('ANALIZA WRAŻLIWOŚCI (+1%%)\n');
    fprintf('Parametr | Tb zaburzone | dTb | wsp. uwarunkowania\n');
    for i=1:length(nazwy)
        dTb = Tb_eps(i) - Tb_ref;
        cond = abs(dTb / Tb_ref)/eps;
        fprintf('%s | %f | %f | %f\n', nazwy(i), Tb_eps(i), dTb, cond);
    end
end

function Tb_end = oblicz_Tb_koncowe(mw_final, h, A, ...
    mb, cb, cw, T0, t_cel, dt)
    
    [~, Tb_temp, ~] = symulator(h, A, mb, mw_final, ...
        cb, cw, T0, [0, t_cel], dt);
    Tb_end = Tb_temp(end);
end

function [x_final, iter_tab] = quasi_newton_raphson(f, x0, dx, d)
    max_iter = 1000;
    xi = x0;
    iter_tab = zeros(max_iter, 4);
    k = 0;

    for i = 1:max_iter
        f_xi    = f(xi);
        f_xi_dx = f(xi + dx);

        k = k + 1;
        iter_tab(k, :) = [xi, f_xi, f_xi_dx, i];

        if abs(f_xi) < d
            break;
        end

        df = (f_xi_dx - f_xi) / dx;
        xi = xi - f_xi / df;
    end

    iter_tab = iter_tab(1:k, :);
    x_final = xi;
end