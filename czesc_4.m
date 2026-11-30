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