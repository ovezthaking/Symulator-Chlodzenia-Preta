function czesc_4

end

function [x_final, iter_tab] = quasi_newton_raphson(f, x0, dx, d)
    max_iter = 1000;
    xi = x0;
    iter_tab = zeros(max_iter, 4);

    for i = 1:max_iter
        f_xi = f(xi);
        f_xi_dx = f(xi+dx);
    
        k = k + 1;
        iter_tab(k, :) = [xi, f_xi, f_xi_dx, i];

        if abs(f(xi)) < d
            break;
        end

        df = (f_xi_dx - f_xi)/dx;

        xi = xi - f_xi/df;
    end
    x_final = xi;
end