function verify_and_plot_keplerian_egg_jamp_v5()
% VERIFY_AND_PLOT_KEPLERIAN_EGG_JAMP_V5
% Unified base-MATLAB verification and 300 DPI graphics suite for:
%   "The Keplerian Egg and its Projective Geometry Across Elliptical, Parabolic, and Hyperbolic Orbits"
%   (Submitted to Journal of Analysis and Mathematical Physics, Springer Nature)
%
% Verifies:
%   Part I   - Elliptical Keplerian egg (0 < e < 1), l = Q*P cross-ratio
%              (P, H; B1, B2) = -1, conjugate-diameter parallelism, and
%              Plucker bitangent decomposition Q1*Q2 - y^2*(alpha*x + beta)^2 = 0.
%   Part II  - Open-orbit extension (e = 1 parabolic C_inf pencil, e > 1
%              hyperbolic -tanh(M_h) pencil), e = sqrt(2) finiteness threshold,
%              bounded-window SVD conditioning, and Earth hyperbolic flyby.
%   Part III - Pole-free [3/3] and [2/2] rational coefficients in u = e^2,
%              batch setup speedup, e = 0.50 kissing-pinch near-real tracking
%              (|Im(t)| < 0.05), in-sample/out-of-sample benchmark, and
%              two-piece [3/3] split across 0.01 <= e <= 0.99.
%
% Exports all 9 paper tables (CSV + jamp_generated_tables.tex) and
% generates 8 figures (300 DPI PNGs in current working directory):
%   - fig1_jamp_elliptical_egg_and_polar.png
%   - fig2_jamp_plucker_bitangent_e060.png
%   - fig3_jamp_open_loci_and_polar.png
%   - fig4_jamp_flyby_tof_and_conditioning.png
%   - fig5_jamp_rational_coeff_fits.png
%   - fig6_jamp_kissing_oval_sensitivity.png
%   - fig7_jamp_benchmark_in_out_sample.png
%   - fig8_jamp_extended_and_two_piece.png
%
% No external MATLAB toolboxes required.
% Usage:
%   >> verify_and_plot_keplerian_egg_jamp_v5

    fprintf('======================================================================\n');
    fprintf('KEPLERIAN EGG UNIFIED JAMP VERIFICATION & GRAPHICS SUITE\n');
    fprintf('======================================================================\n\n');

    % Table 1 normalized SVD reference coefficients (c22 = 1, a = 1)
    E_tab = [0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90];
    T1.c04 = [0.49955221, 0.498189021, 0.492453987, 0.481985483, 0.46567219, 0.44224479, 0.410229538, 0.367597651, 0.310693356, 0.229855789];
    T1.c03 = [-0.074501377, -0.147429432, -0.282887358, -0.397197191, -0.48508179, -0.544317431, -0.573814377, -0.57134465, -0.530300631, -0.4297413];
    T1.c02 = [-0.122659524, -0.115737587, -0.089455949, -0.05008177, -0.002659171, 0.047765209, 0.09650967, 0.138772418, 0.168015997, 0.170413802];
    T1.c21 = [-0.074607724, -0.14827653, -0.289556813, -0.419214857, -0.536103826, -0.642297807, -0.742378768, -0.84351217, -0.958527678, -1.124775165];
    T1.c01 = [0.013925073, 0.027381899, 0.051220042, 0.068899341, 0.079134145, 0.081773444, 0.077321821, 0.066494415, 0.049929886, 0.027983197];
    T1.c40 = [0.50044985, 0.501844043, 0.508082659, 0.52081074, 0.543620988, 0.582361471, 0.647614907, 0.762303683, 0.990699844, 1.626272159];
    T1.c20 = [-0.124695837, -0.123794842, -0.120351704, -0.115108275, -0.108587455, -0.101225172, -0.093261413, -0.084663304, -0.074957301, -0.062442476];
    T1.c00 = [5.27e-17, 1.59e-16, -6.47e-16, -2.33e-13, -1.60e-11, -4.49e-10, -7.20e-09, -7.85e-08, -6.50e-07, -4.59e-06];

    % ----------------------------------------------------------------------
    % PART I: ELLIPTICAL l = Q*P & PLUCKER BITANGENT DECOMPOSITION
    % ----------------------------------------------------------------------
    [cr_ell, slope_diff_ell] = verify_elliptical_polar(0.60, -0.55);
    disc = 1.0 - 4.0 .* T1.c04 .* T1.c40;
    pl_all = cell(1, numel(E_tab));
    max_pl_res = 0.0;
    for k = 1:numel(E_tab)
        ck = struct('c04', T1.c04(k), 'c03', T1.c03(k), 'c02', T1.c02(k), 'c21', T1.c21(k), ...
                    'c01', T1.c01(k), 'c40', T1.c40(k), 'c20', T1.c20(k), 'c00', T1.c00(k), 'c22', 1.0);
        pl_all{k} = solve_plucker_bitangent(ck);
        max_pl_res = max(max_pl_res, pl_all{k}.max_res);
    end
    pl60 = pl_all{7};

    fprintf('PART I: ELLIPTICAL POLARITY & PLUCKER BITANGENT DECOMPOSITION\n');
    fprintf('   e=0.60, M=-0.55: (P, H; B1, B2) = %.12f, |slope diff| = %.3e\n', cr_ell, slope_diff_ell);
    fprintf('   c22^2 - 4*c04*c40: e=0.05 -> %.3e, e=0.60 -> %.3e, e=0.90 -> %.3e\n', disc(1), disc(7), disc(10));
    fprintf('   Plucker match across [0.05, 0.90]: max residual = %.3e (e=0.60: %.3e)\n\n', max_pl_res, pl60.max_res);

    % ----------------------------------------------------------------------
    % PART II: OPEN-ORBIT EXTENSION (e = 1, e > 1) & EARTH FLYBY
    % ----------------------------------------------------------------------
    [cr_hyp, slope_diff_hyp] = verify_hyperbolic_polar(1.522, 0.20);
    mu_e = 398600.4418; Re = 6378.137; v_inf = 5.5; hp = 500.0;
    rp_fly = Re + hp; a_fly = mu_e / v_inf^2; tau_fly = a_fly / v_inf / 60.0;
    e_fly = 1.0 + rp_fly / a_fly;
    t_fly = [0, 20, 40, 60, 80];
    H_fly = solve_kepler_hyp_vec(t_fly / tau_fly, e_fly, 1e-14);
    nu_fly = 2.0 * atan(sqrt((e_fly + 1) / (e_fly - 1)) * tanh(H_fly / 2));
    r_fly = a_fly * (e_fly^2 - 1) ./ (1 + e_fly * cos(nu_fly));
    res4_fly = poly_svd_residual_hyp(e_fly, 4, 2.0, 300);
    res8_fly = poly_svd_residual_hyp(e_fly, 8, 2.0, 300);

    fprintf('PART II: OPEN-ORBIT POLARITY & EARTH HYPERBOLIC FLYBY\n');
    fprintf('   e=1.522, M_h=0.20: (P, H; B1, B2) = %.12f, |slope diff| = %.3e\n', cr_hyp, slope_diff_hyp);
    fprintf('   Earth flyby (v_inf=5.5 km/s, h_p=500 km): e=%.6f, tau=%.2f min\n', e_fly, tau_fly);
    fprintf('   t=80 min: nu=%.3f deg, r=%.2f km | SVD |M_h|<=2.0: d=4 -> %.2e, d=8 -> %.2e\n\n', ...
        rad2deg(nu_fly(end)), r_fly(end), res4_fly, res8_fly);

    % ----------------------------------------------------------------------
    % PART III: [3/3] RATIONAL FITS, KISSING PINCH, & 0.01 <= e <= 0.99
    % ----------------------------------------------------------------------
    rat = fit_rational_33(E_tab, T1);
    names = {'c04','c03','c02','c21','c01','c40','c20'};
    overall_max_err = 0.0;
    for k = 1:numel(names)
        err_k = max(abs(eval_single_rational_33(E_tab, rat.(names{k})) - T1.(names{k})));
        overall_max_err = max(overall_max_err, err_k);
    end

    % e = 0.50 kissing pinch
    e_pinch_val = 0.50;
    M_pinch = linspace(0.75, 0.93, 401)';
    e_pinch = e_pinch_val * ones(size(M_pinch));
    c_pinch = eval_rational_33_vec(e_pinch, rat);
    [nu_p_real, n_p_splits, ~] = solve_egg_rays_quartic(M_pinch, e_pinch, c_pinch, false);
    [nu_p_trk,  ~, n_p_rec]    = solve_egg_rays_quartic(M_pinch, e_pinch, c_pinch, true);
    E_p_ex = solve_kepler_nr_vec(M_pinch, e_pinch, 1e-15);
    nu_p_ex = 2.0 * atan2(sqrt(1 + e_pinch_val) * sin(E_p_ex / 2), sqrt(1 - e_pinch_val) * cos(E_p_ex / 2));

    % In-sample & out-of-sample benchmark
    E_mid = [0.075, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85];
    Ms_b = linspace(0.02, pi - 0.02, 200)';
    svd_rms = zeros(size(E_tab)); svd_max = zeros(size(E_tab));
    r33_in_rms = zeros(size(E_tab)); r33_in_max = zeros(size(E_tab));
    r22_in_rms = zeros(size(E_tab)); r22_in_max = zeros(size(E_tab));
    for k = 1:numel(E_tab)
        ek = E_tab(k);
        ck_s = struct('c04', T1.c04(k)*ones(size(Ms_b)), 'c03', T1.c03(k)*ones(size(Ms_b)), ...
                      'c02', T1.c02(k)*ones(size(Ms_b)), 'c21', T1.c21(k)*ones(size(Ms_b)), ...
                      'c01', T1.c01(k)*ones(size(Ms_b)), 'c40', T1.c40(k)*ones(size(Ms_b)), ...
                      'c20', T1.c20(k)*ones(size(Ms_b)), 'c00', T1.c00(k)*ones(size(Ms_b)), 'c22', ones(size(Ms_b)));
        [nu_s, ~, ~] = solve_egg_rays_quartic(Ms_b, ek*ones(size(Ms_b)), ck_s, true);
        [nu_3, ~, ~] = solve_egg_rays_quartic(Ms_b, ek*ones(size(Ms_b)), eval_rational_33_vec(ek*ones(size(Ms_b)), rat), true);
        [nu_2, ~, ~] = solve_egg_rays_quartic(Ms_b, ek*ones(size(Ms_b)), eval_rational_22_vec(ek*ones(size(Ms_b))), true);
        E_ex = solve_kepler_nr_vec(Ms_b, ek*ones(size(Ms_b)), 1e-15);
        nu_ex = 2.0 * atan2(sqrt(1 + ek).*sin(E_ex/2), sqrt(1 - ek).*cos(E_ex/2));
        svd_rms(k) = sqrt(mean((nu_s - nu_ex).^2)); svd_max(k) = max(abs(nu_s - nu_ex));
        r33_in_rms(k) = sqrt(mean((nu_3 - nu_ex).^2)); r33_in_max(k) = max(abs(nu_3 - nu_ex));
        r22_in_rms(k) = sqrt(mean((nu_2 - nu_ex).^2)); r22_in_max(k) = max(abs(nu_2 - nu_ex));
    end
    r33_out_rms = zeros(size(E_mid)); r33_out_max = zeros(size(E_mid));
    for k = 1:numel(E_mid)
        ek = E_mid(k);
        [nu_3, ~, ~] = solve_egg_rays_quartic(Ms_b, ek*ones(size(Ms_b)), eval_rational_33_vec(ek*ones(size(Ms_b)), rat), true);
        E_ex = solve_kepler_nr_vec(Ms_b, ek*ones(size(Ms_b)), 1e-15);
        nu_ex = 2.0 * atan2(sqrt(1 + ek).*sin(E_ex/2), sqrt(1 - ek).*cos(E_ex/2));
        r33_out_rms(k) = sqrt(mean((nu_3 - nu_ex).^2)); r33_out_max(k) = max(abs(nu_3 - nu_ex));
    end

    % Extended 0.01 <= e <= 0.99 & Two-Piece [3/3] Split
    es_ext = [0.01, 0.02, 0.03, 0.04, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, ...
              0.60, 0.70, 0.80, 0.85, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99];
    rms_0nr = zeros(size(es_ext)); rms_2nr = zeros(size(es_ext));
    tp_rms  = zeros(size(es_ext)); svd8_rms = zeros(size(es_ext));
    for ie = 1:numel(es_ext)
        ev = es_ext(ie);
        ce = eval_rational_33_vec(ev*ones(size(Ms_b)), rat);
        [nu0, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), ce, true);
        E_ex = solve_kepler_nr_vec(Ms_b, ev*ones(size(Ms_b)), 1e-15);
        nu_ex = 2.0 * atan2(sqrt(1 + ev).*sin(E_ex/2), sqrt(1 - ev).*cos(E_ex/2));
        E0 = atan2(sqrt(1 - ev^2).*sin(nu0), ev + cos(nu0)); E0(E0 < 0) = E0(E0 < 0) + 2*pi;
        E1 = E0 - (E0 - ev.*sin(E0) - Ms_b)./(1 - ev.*cos(E0));
        E2 = E1 - (E1 - ev.*sin(E1) - Ms_b)./(1 - ev.*cos(E1));
        nu2 = 2.0 * atan2(sqrt(1 + ev).*sin(E2/2), sqrt(1 - ev).*cos(E2/2));
        rms_0nr(ie) = sqrt(mean((nu0 - nu_ex).^2));
        rms_2nr(ie) = max(sqrt(mean((nu2 - nu_ex).^2)), 1e-16);

        if ev <= 0.90
            ctp = ce;
        else
            ctp = eval_rational_33_high_e_vec(ev*ones(size(Ms_b)));
        end
        [nutp, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), ctp, true);
        tp_rms(ie) = sqrt(mean((nutp - nu_ex).^2));

        cs8 = svd_8col_coeffs_single(ev);
        cs8_v = struct('c04', cs8.c04*ones(size(Ms_b)), 'c03', cs8.c03*ones(size(Ms_b)), ...
                       'c02', cs8.c02*ones(size(Ms_b)), 'c21', cs8.c21*ones(size(Ms_b)), ...
                       'c01', cs8.c01*ones(size(Ms_b)), 'c40', cs8.c40*ones(size(Ms_b)), ...
                       'c20', cs8.c20*ones(size(Ms_b)), 'c00', zeros(size(Ms_b)), 'c22', ones(size(Ms_b)));
        [nus8, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), cs8_v, true);
        svd8_rms(ie) = max(sqrt(mean((nus8 - nu_ex).^2)), 1e-16);
    end

    fprintf('PART III: RATIONAL FITS, KISSING PINCH, & EXTENDED DOMAIN\n');
    fprintf('   Table 1 [3/3] max coeff error = %.3e (threshold <= 4.24e-6)\n', overall_max_err);
    fprintf('   e=0.50 pinch (%d/%d splits): real-only = %.3e rad | near-real = %.3e rad\n', ...
        n_p_rec, n_p_splits, max(abs(nu_p_real - nu_p_ex)), max(abs(nu_p_trk - nu_p_ex)));
    fprintf('   Extended 0.01..0.99: e=0.01 RMS=%.2e | e=0.99 primary=%.2e vs 2-piece=%.2e\n\n', ...
        rms_0nr(1), rms_0nr(end), tp_rms(end));

    % ----------------------------------------------------------------------
    % EXPORT ALL 9 PAPER TABLES (CSV + LaTeX)
    % ----------------------------------------------------------------------
    export_all_jamp_tables(E_tab, T1, rat, e_fly, a_fly, tau_fly, t_fly, ...
        es_ext, Ms_b, rms_0nr, rms_2nr, tp_rms, svd8_rms);

    % ----------------------------------------------------------------------
    % GENERATE ALL 8 FIGURES (300 DPI)
    % ----------------------------------------------------------------------
    plot_fig1_elliptical_and_polar();
    plot_fig2_plucker_e060(T1, pl60);
    plot_fig3_open_loci_and_polar();
    plot_fig4_flyby_and_conditioning(e_fly, a_fly, tau_fly, Re, t_fly);
    plot_fig5_rational_fits(E_tab, T1, rat, overall_max_err);
    plot_fig6_kissing_sensitivity(e_pinch_val, M_pinch, c_pinch, nu_p_real, nu_p_trk, nu_p_ex, n_p_splits, n_p_rec);
    plot_fig7_benchmark_in_out(E_tab, E_mid, svd_rms, svd_max, r33_in_rms, r33_in_max, r33_out_rms, r33_out_max, r22_in_rms, r22_in_max);
    plot_fig8_extended_and_two_piece(es_ext, rms_0nr, rms_2nr, tp_rms, svd8_rms);

    fprintf('All verification checks, 9 exported tables, and 8 figures completed successfully.\n');
end

% =========================================================================
% VERIFICATION HELPERS
% =========================================================================
function [cr, slope_diff] = verify_elliptical_polar(e, M0)
    b = sqrt(1 - e^2);
    E0 = solve_kepler_nr_vec(M0, e, 1e-15);
    nu0 = 2*atan2(sqrt(1+e)*sin(E0/2), sqrt(1-e)*cos(E0/2));
    xp = e*tan(nu0)/(tan(nu0) - tan(M0)); yp = xp*tan(M0);
    Q = diag([1, 1/b^2, -1]);
    ell = Q * [xp; yp; 1];
    cnu = cos(nu0); snu = sin(nu0);
    sr = roots([cnu^2 + snu^2/b^2, 2*e*cnu, e^2 - 1]);
    sP = (xp - e)/cnu;
    sH = -(ell(1)*e + ell(3))/(ell(1)*cnu + ell(2)*snu);
    cr = ((sP - sr(1))*(sH - sr(2))) / ((sP - sr(2))*(sH - sr(1)));
    slope_ell = -ell(1)/ell(2);
    slope_conj = -b^2 / tan(M0);
    slope_diff = abs(slope_ell - slope_conj);
end

function [cr, slope_diff] = verify_hyperbolic_polar(e, Mh0)
    b = sqrt(e^2 - 1);
    H0 = solve_kepler_hyp_vec(Mh0, e, 1e-14);
    nu0 = 2*atan(sqrt((e+1)/(e-1))*tanh(H0/2));
    xp = e*tanh(Mh0)/(tan(nu0) + tanh(Mh0)); yp = xp*tan(nu0);
    Q = [1, 0, -e; 0, -1/(e^2-1), 0; -e, 0, e^2-1];
    ell = Q * [xp; yp; 1];
    cnu = cos(nu0); snu = sin(nu0);
    sr = roots([cnu^2 - snu^2/b^2, -2*e*cnu, e^2 - 1]);
    sP = xp / cnu;
    sH = -ell(3) / (ell(1)*cnu + ell(2)*snu);
    cr = ((sP - sr(1))*(sH - sr(2))) / ((sP - sr(2))*(sH - sr(1)));
    slope_ell = -ell(1)/ell(2);
    slope_conj = -b^2 / tanh(Mh0);
    slope_diff = abs(slope_ell - slope_conj);
end

function res = poly_svd_residual_hyp(e, deg, M_max, n_pts)
    Mh = linspace(-M_max, M_max, n_pts)';
    H = solve_kepler_hyp_vec(Mh, e, 1e-14);
    nu = 2.0 * atan(sqrt((e+1)/(e-1)) * tanh(H/2));
    xp = e * tanh(Mh) ./ (tan(nu) + tanh(Mh));
    yp = xp .* tan(nu);
    R = [];
    for d = deg:-1:0
        for j = 0:d
            R = [R, (xp.^(d - j)) .* (yp.^j)]; %#ok<AGROW>
        end
    end
    [~, ~, V] = svd(R, 'econ');
    res = max(abs(R * V(:, end)));
end

function H = solve_kepler_hyp_vec(Mh, e, tol)
    H = asinh(Mh ./ e);
    for k = 1:80
        dH = -(e .* sinh(H) - H - Mh) ./ (e .* cosh(H) - 1.0);
        H = H + dH;
        if max(abs(dH)) < tol, break; end
    end
end

function nu = solve_barker(Mp)
    D = nthroot(3*Mp + sqrt(1 + 9*Mp.^2), 3);
    nu = 2.0 * atan(D - 1.0 ./ D);
end

function E = solve_kepler_nr_vec(M, e, tol)
    E = M; E(e >= 0.8) = pi;
    for k = 1:80
        dE = -(E - e .* sin(E) - M) ./ (1.0 - e .* cos(E));
        E = E + dE;
        if max(abs(dE)) < tol, break; end
    end
end

% =========================================================================
% RATIONAL [3/3], [2/2], & HIGH-E BRANCH EVALUATION
% =========================================================================
function rat = fit_rational_33(E_tab, T1)
    names = {'c04','c03','c02','c21','c01','c40','c20'};
    is_even = [true, false, true, false, false, true, true];
    e0_lim = struct('c04', 0.5, 'c40', 0.5, 'c02', -0.125, 'c20', -0.125);
    rat = struct();
    for k = 1:numel(names)
        nm = names{k}; c_pts = T1.(nm);
        if is_even(k)
            e_fit = [0.0, E_tab]'; y_fit = [e0_lim.(nm), c_pts]';
            s_fit = ones(size(e_fit)); c_targ = y_fit;
        else
            e_fit = E_tab'; s_fit = e_fit;
            y_fit = c_pts' ./ s_fit; c_targ = c_pts';
        end
        u = e_fit.^2;
        A_lin = [ones(size(u)), u, u.^2, u.^3, -y_fit.*u, -y_fit.*(u.^2), -y_fit.*(u.^3)];
        p = A_lin \ y_fit;
        lambda = 1e-12;
        for iter = 1:100
            a = p(1:4); b = p(5:7);
            num = a(1) + a(2)*u + a(3)*(u.^2) + a(4)*(u.^3);
            den = 1.0 + b(1)*u + b(2)*(u.^2) + b(3)*(u.^3);
            r = s_fit .* (num ./ den) - c_targ;
            J = zeros(numel(u), 7);
            for j = 0:3, J(:, j+1) = s_fit .* (u.^j) ./ den; end
            for j = 1:3, J(:, 4+j) = -s_fit .* num .* (u.^j) ./ (den.^2); end
            dp = -(J'*J + lambda*eye(7)) \ (J'*r);
            p_new = p + dp;
            an = p_new(1:4); bn = p_new(5:7);
            r_new = s_fit .* ((an(1)+an(2)*u+an(3)*u.^2+an(4)*u.^3)./(1+bn(1)*u+bn(2)*u.^2+bn(3)*u.^3)) - c_targ;
            if norm(r_new) <= norm(r)
                p = p_new; lambda = max(lambda * 0.3, 1e-15);
                if norm(dp) < 1e-14, break; end
            else
                lambda = lambda * 10.0;
            end
        end
        rat.(nm).a = p(1:4); rat.(nm).b = p(5:7); rat.(nm).even = is_even(k);
    end
end

function val = eval_single_rational_33(e, rp)
    u = e.^2; a = rp.a; b = rp.b;
    num = ((a(4).*u + a(3)).*u + a(2)).*u + a(1);
    den = ((b(3).*u + b(2)).*u + b(1)).*u + 1.0;
    if rp.even, val = num ./ den; else, val = e .* (num ./ den); end
end

function c = eval_rational_33_vec(e, rat)
    c.c22 = ones(size(e)); c.c00 = zeros(size(e));
    names = {'c04','c03','c02','c21','c01','c40','c20'};
    for k = 1:numel(names), c.(names{k}) = eval_single_rational_33(e, rat.(names{k})); end
end

function c = eval_rational_22_vec(e)
    u = e.^2; c.c22 = ones(size(e)); c.c00 = zeros(size(e));
    c.c04 = (0.499859 + 8.467852*u - 7.778851*(u.^2)) ./ (1.0 + 17.240916*u - 7.866226*(u.^2));
    c.c03 = e .* ((-1.495182 + 0.792406*u + 0.498924*(u.^2)) ./ (1.0 + 0.887505*u - 0.940988*(u.^2)));
    c.c02 = (-0.124892 + 0.880087*u - 0.728363*(u.^2)) ./ (1.0 + 0.402099*u - 1.035814*(u.^2));
    c.c21 = e .* ((-1.495398 - 0.113168*u + 1.013744*(u.^2)) ./ (1.0 + 0.935586*u - 1.554818*(u.^2)));
    c.c01 = e .* ((0.280080 - 0.173363*u - 0.104554*(u.^2)) ./ (1.0 + 1.650096*u - 0.078330*(u.^2)));
    c.c40 = (0.500164 + 1.429497*u - 0.468683*(u.^2)) ./ (1.0 + 2.532308*u - 3.384698*(u.^2));
    c.c20 = (-0.124989 + 0.037750*u + 0.058364*(u.^2)) ./ (1.0 + 0.667097*u - 0.977954*(u.^2));
end

function c = eval_rational_33_high_e_vec(e)
    w = (e.^2 - 0.88^2) ./ (0.99^2 - 0.88^2);
    c.c22 = ones(size(e)); c.c00 = zeros(size(e));
    c.c04 = (0.255902 - 0.489846*w + 0.276061*(w.^2) - 0.039188*(w.^3)) ./ (1.0 - 1.536650*w + 0.548130*(w.^2) + 0.008520*(w.^3));
    c.c03 = e .* ((-0.538469 + 1.039765*w - 0.594818*(w.^2) + 0.087009*(w.^3)) ./ (1.0 - 1.539871*w + 0.526796*(w.^2) + 0.033076*(w.^3)));
    c.c02 = (0.181452 - 0.186739*w - 0.074310*(w.^2) + 0.084797*(w.^3)) ./ (1.0 - 1.037324*w - 0.256648*(w.^2) + 0.324875*(w.^3));
    c.c21 = e .* ((-1.263334 + 1.013983*w + 0.635710*(w.^2) - 0.478209*(w.^3)) ./ (1.0 - 0.922220*w - 0.526141*(w.^2) + 0.479162*(w.^3)));
    c.c01 = e .* ((0.038930 - 0.090250*w + 0.067741*(w.^2) - 0.016250*(w.^3)) ./ (1.0 - 1.418558*w + 0.374429*(w.^2) + 0.070184*(w.^3)));
    c.c40 = (1.411688 - 0.998926*w - 0.233397*(w.^2) + 0.106683*(w.^3)) ./ (1.0 - 1.420961*w + 0.266945*(w.^2) + 0.174016*(w.^3));
    c.c20 = (-0.064989 + 0.123005*w - 0.070582*(w.^2) + 0.011434*(w.^3)) ./ (1.0 - 1.645681*w + 0.718228*(w.^2) - 0.052547*(w.^3));
end

function c = svd_8col_coeffs_single(e)
    Ms = linspace(0.02, pi - 0.02, 200)';
    Es = solve_kepler_nr_vec(Ms, e * ones(size(Ms)), 1e-15);
    nus = 2.0 * atan2(sqrt(1 + e) * sin(Es / 2), sqrt(1 - e) * cos(Es / 2));
    xp = e * tan(nus) ./ (tan(nus) - tan(Ms)); yp = xp .* tan(Ms);
    R = [xp.^4, xp.^3, (xp.^2).*(yp.^2), xp.^2, xp.*(yp.^2), xp, yp.^4, yp.^2];
    [~, ~, V] = svd(R, 'econ'); v = V(:, end); v = v ./ v(3);
    c.c04 = v(1); c.c03 = v(2); c.c22 = 1.0; c.c02 = v(4);
    c.c21 = v(5); c.c01 = v(6); c.c40 = v(7); c.c20 = v(8); c.c00 = 0.0;
end

function pl = solve_plucker_bitangent(c)
    rx = sort(real(roots([c.c04, c.c03, c.c02, c.c01, c.c00])));
    r1 = rx(1:2); r2 = rx(3:4);
    A1 = 1.0; C1 = -(r1(1) + r1(2)); D1 = r1(1) * r1(2);
    A2 = c.c04; C2 = -c.c04 * (r2(1) + r2(2)); D2 = c.c04 * r2(1) * r2(2);
    B1_g = linspace(0.2, 8.0, 2000); B2_g = c.c40 ./ B1_g;
    g = (B1_g.*C2 + C1.*B2_g - c.c21).^2 - 4*(A1.*B2_g + B1_g.*A2 - c.c22).*(B1_g.*D2 + D1.*B2_g - c.c20);
    [~, idx] = min(abs(g)); B1 = B1_g(idx);
    for iter = 1:40
        B2 = c.c40 / B1; dB2 = -c.c40 / (B1^2);
        f1 = B1*C2 + C1*B2 - c.c21; df1 = C2 + C1*dB2;
        f2 = A1*B2 + B1*A2 - c.c22; df2 = A1*dB2 + A2;
        f3 = B1*D2 + D1*B2 - c.c20; df3 = D2 + D1*dB2;
        val = f1^2 - 4*f2*f3; dval = 2*f1*df1 - 4*(df2*f3 + f2*df3);
        B1 = B1 - val / dval; if abs(val) < 1e-15, break; end
    end
    B2 = c.c40 / B1;
    alpha = sqrt(max(A1*B2 + B1*A2 - c.c22, 0.0));
    bmag = sqrt(max(B1*D2 + D1*B2 - c.c20, 0.0));
    if abs(B1*C2 + C1*B2 - 2*alpha*bmag - c.c21) <= abs(B1*C2 + C1*B2 + 2*alpha*bmag - c.c21)
        beta = bmag;
    else
        beta = -bmag;
    end
    rv = [A1*A2-c.c04, A1*C2+C1*A2-c.c03, A1*D2+C1*C2+D1*A2-c.c02, C1*D2+D1*C2-c.c01, ...
          D1*D2-c.c00, A1*B2+B1*A2-alpha^2-c.c22, B1*C2+C1*B2-2*alpha*beta-c.c21, B1*D2+D1*B2-beta^2-c.c20, B1*B2-c.c40];
    pl.A1=A1; pl.B1=B1; pl.C1=C1; pl.D1=D1; pl.A2=A2; pl.B2=B2; pl.C2=C2; pl.D2=D2;
    pl.alpha=alpha; pl.beta=beta; pl.x_apo=rx(1); pl.x_c=rx(2); pl.x_peri=rx(3); pl.x_ghost=rx(4);
    pl.max_res = max(abs(rv));
end

function [nu_out, n_splits, n_rec] = solve_egg_rays_quartic(M, e, c, use_near_real)
    N = numel(M); nu_out = nan(N, 1); n_splits = 0; n_rec = 0;
    cm = cos(M); sm = sin(M);
    p4 = c.c04.*(cm.^4) + (cm.^2).*(sm.^2) + c.c40.*(sm.^4);
    p3 = c.c03.*(cm.^3) + c.c21.*cm.*(sm.^2);
    p2 = c.c02.*(cm.^2) + c.c20.*(sm.^2);
    p1 = c.c01.*cm;
    for k = 1:N
        rts = roots([p4(k), p3(k), p2(k), p1(k), 0.0]);
        rts = rts(abs(rts) > 1e-12);
        rp = real(rts(abs(imag(rts)) < 1e-9 & real(rts) > 0));
        if isempty(rp)
            n_splits = n_splits + 1;
            if use_near_real
                nr = real(rts(abs(imag(rts)) < 0.05 & real(rts) > 0));
                if ~isempty(nr), cands = nr; n_rec = n_rec + 1; else, cands = 0.5; end
            else
                cands = 0.5;
            end
        else
            cands = rp;
        end
        best_res = inf; best_nu = 0.0;
        for j = 1:numel(cands)
            tp = cands(j);
            nuc = atan2(tp*sm(k), tp*cm(k) - e(k)); if nuc < 0, nuc = nuc + 2*pi; end
            Ec = atan2(sqrt(1 - e(k)^2)*sin(nuc), e(k) + cos(nuc)); if Ec < 0, Ec = Ec + 2*pi; end
            res = abs(Ec - e(k)*sin(Ec) - M(k));
            if res < best_res, best_res = res; best_nu = nuc; end
        end
        nu_out(k) = best_nu;
    end
end

% =========================================================================
% GRAPHICS GENERATION (8 FIGURES, 300 DPI)
% =========================================================================
function plot_fig1_elliptical_and_polar()
    blue=[0,0.447,0.698]; orange=[0.902,0.624,0]; green=[0,0.620,0.451]; verm=[0.835,0.369,0]; navy=[0.106,0.165,0.290];
    M_g = linspace(0.001, 2*pi - 0.001, 800)';
    fig = figure('Color', 'w', 'Position', [80, 80, 1280, 540]);

    subplot(1, 2, 1); hold on; grid on; box off;
    es = [0.2, 0.5, 0.8]; cols = {blue, orange, green};
    for k = 1:3
        ev = es(k);
        E = solve_kepler_nr_vec(M_g, ev*ones(size(M_g)), 1e-13);
        nu = 2*atan2(sqrt(1+ev)*sin(E/2), sqrt(1-ev)*cos(E/2));
        xp = ev*tan(nu)./(tan(nu) - tan(M_g)); yp = xp.*tan(M_g);
        plot(xp, yp, '-', 'Color', cols{k}, 'LineWidth', 2.0);
    end
    th = linspace(0, 2*pi, 400);
    plot(cos(th), sqrt(1-0.8^2)*sin(th), '--', 'Color', navy, 'LineWidth', 1.2);
    plot(0, 0, 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
    for k = 1:3
        plot(es(k), 0, 'p', 'Color', cols{k}, 'MarkerFaceColor', cols{k}, 'MarkerSize', 10, 'HandleVisibility', 'off');
    end
    axis equal; xlim([-1.05, 1.05]); ylim([-0.68, 0.68]);
    xlabel('x (units of a, center C at origin)'); ylabel('y (units of a)');
    title('Elliptical Keplerian Egg Family (0 < e < 1)');
    legend({'Egg e = 0.2 (F at +0.2)', 'Egg e = 0.5 (F at +0.5)', 'Egg e = 0.8 (F at +0.8)', ...
            'Orbital ellipse (e = 0.8)', 'Center C = (0, 0)'}, 'Location', 'northwest');

    subplot(1, 2, 2); hold on; grid on; box off;
    e = 0.60; b = sqrt(1-e^2); M0 = -0.55;
    E0 = solve_kepler_nr_vec(M0, e, 1e-15);
    nu0 = 2*atan2(sqrt(1+e)*sin(E0/2), sqrt(1-e)*cos(E0/2));
    xp = e*tan(nu0)/(tan(nu0)-tan(M0)); yp = xp*tan(M0);
    ell = diag([1, 1/b^2, -1]) * [xp; yp; 1];

    % Egg curve for e = 0.60
    E_egg = solve_kepler_nr_vec(M_g, e*ones(size(M_g)), 1e-13);
    nu_egg = 2*atan2(sqrt(1+e)*sin(E_egg/2), sqrt(1-e)*cos(E_egg/2));
    xe6 = e*tan(nu_egg)./(tan(nu_egg) - tan(M_g)); ye6 = xe6.*tan(M_g);

    % True-anomaly secant intersections B1, B2 and harmonic conjugate H
    dx_s = cos(nu0); dy_s = sin(nu0);
    A_q = dx_s^2 + dy_s^2/b^2; B_q = 2*e*dx_s; C_q = e^2 - 1;
    s_roots = sort(roots([A_q, B_q, C_q]));
    B1 = [e + s_roots(1)*dx_s, s_roots(1)*dy_s];
    B2 = [e + s_roots(2)*dx_s, s_roots(2)*dy_s];
    s_H = -(ell(1)*e + ell(3)) / (ell(1)*dx_s + ell(2)*dy_s);
    H_pt = [e + s_H*dx_s, s_H*dy_s];

    plot(cos(th), b*sin(th), '-', 'Color', blue, 'LineWidth', 2.0);
    plot(xe6, ye6, '--', 'Color', green, 'LineWidth', 1.8);
    s_line = linspace(-2.2, 2.2, 50);
    plot(e + s_line*dx_s, s_line*dy_s, '-', 'Color', [0.13 0.13 0.13], 'LineWidth', 1.2);
    t_ray = linspace(-0.9, 1.0, 50);
    plot(t_ray*cos(M0), t_ray*sin(M0), '-.', 'Color', navy, 'LineWidth', 1.4);
    xl = linspace(-1.25, 1.85, 50);
    plot(xl, -(ell(1)*xl + ell(3))/ell(2), '-', 'Color', verm, 'LineWidth', 2.2);
    plot(xl, -(ell(1)/ell(2))*xl, ':', 'Color', orange, 'LineWidth', 1.8);

    % Markers and point annotations
    plot(0, 0, 'o', 'Color', navy, 'MarkerFaceColor', navy, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(-0.08, -0.10, 'C', 'FontWeight', 'bold', 'Color', navy, 'FontSize', 10);
    plot(e, 0, 'o', 'Color', verm, 'MarkerFaceColor', verm, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(e+0.05, -0.09, 'F', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 10);
    plot(xp, yp, 'o', 'Color', green, 'MarkerFaceColor', green, 'MarkerSize', 7, 'HandleVisibility', 'off');
    text(xp+0.05, yp-0.06, 'P', 'FontWeight', 'bold', 'Color', green, 'FontSize', 10);
    plot(B1(1), B1(2), 'o', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(B1(1)+0.05, B1(2)-0.06, 'B_1', 'FontWeight', 'bold', 'Color', blue, 'FontSize', 10);
    plot(B2(1), B2(2), 'o', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(B2(1)-0.16, B2(2)-0.11, 'B_2', 'FontWeight', 'bold', 'Color', blue, 'FontSize', 10);
    plot(H_pt(1), H_pt(2), 'o', 'Color', orange, 'MarkerFaceColor', orange, 'MarkerSize', 7, 'HandleVisibility', 'off');
    text(H_pt(1)+0.05, H_pt(2)-0.03, 'H', 'FontWeight', 'bold', 'Color', orange, 'FontSize', 10);

    axis equal; xlim([-1.25, 1.85]); ylim([-1.75, 1.25]);
    xlabel('x (units of a, center C at origin)'); ylabel('y (units of a)');
    title('Projective Polarity l = Q P at e = 0.60, M = -0.55 rad');
    legend({'Orbital ellipse Q = 0', 'Keplerian egg (e = 0.60)', 'True-anomaly secant', ...
            'Mean-anomaly ray (from C)', 'Polar line l = Q P', 'Conjugate diameter (|| l)'}, 'Location', 'northwest');

    sgtitle('Elliptical Keplerian Egg Family and Projective Polar Characterization l = Q P', 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig1_jamp_elliptical_egg_and_polar.png', 'Resolution', 300);
    close(fig);
end

function plot_fig2_plucker_e060(T1, pl)
    blue=[0,0.447,0.698]; orange=[0.902,0.624,0]; green=[0,0.620,0.451]; verm=[0.835,0.369,0]; navy=[0.106,0.165,0.290];
    e = 0.60; b = sqrt(1 - e^2); k = 7;
    [X, Y] = meshgrid(linspace(-1.6, 1.2, 500), linspace(-0.9, 0.9, 400));
    F_egg = T1.c04(k)*X.^4 + T1.c03(k)*X.^3 + (X.^2).*(Y.^2) + T1.c02(k)*X.^2 + ...
            T1.c21(k)*X.*(Y.^2) + T1.c01(k)*X + T1.c40(k)*Y.^4 + T1.c20(k)*Y.^2 + T1.c00(k);
    Q1 = pl.A1*X.^2 + pl.B1*Y.^2 + pl.C1*X + pl.D1;
    Q2 = pl.A2*X.^2 + pl.B2*Y.^2 + pl.C2*X + pl.D2;
    th = linspace(0, 2*pi, 400);
    fig = figure('Color', 'w', 'Position', [100, 100, 920, 580]); hold on; grid on; box off;
    plot(cos(th), b*sin(th), '-', 'Color', navy, 'LineWidth', 1.8);
    contour(X, Y, F_egg, [0, 0], 'Color', blue, 'LineWidth', 2.4);
    contour(X, Y, Q1, [0, 0], '--', 'Color', green, 'LineWidth', 1.8);
    contour(X, Y, Q2, [0, 0], '-.', 'Color', orange, 'LineWidth', 1.8);
    x_bt = -pl.beta / pl.alpha;
    xline(x_bt, ':', 'Color', verm, 'LineWidth', 2.2);

    % Key x-axis points: x_apo, C=(0,0), F=(e,0), x_peri, x_ghost
    pts_x = [pl.x_apo, 0, e, pl.x_peri, pl.x_ghost];
    plot(pts_x, zeros(size(pts_x)), 'o', 'Color', navy, 'MarkerFaceColor', navy, 'MarkerSize', 7, 'HandleVisibility', 'off');
    text(pl.x_apo-0.02, -0.09, 'x_{apo}', 'FontSize', 9, 'Color', navy, 'HorizontalAlignment', 'center');
    text(0.0, -0.09, 'C', 'FontSize', 9, 'FontWeight', 'bold', 'Color', navy, 'HorizontalAlignment', 'center');
    text(e, -0.09, 'F', 'FontSize', 9, 'FontWeight', 'bold', 'Color', navy, 'HorizontalAlignment', 'center');
    text(pl.x_peri-0.02, 0.08, 'x_{peri}', 'FontSize', 9, 'Color', navy, 'HorizontalAlignment', 'center');
    text(pl.x_ghost+0.02, -0.09, 'x_{ghost}', 'FontSize', 9, 'Color', navy, 'HorizontalAlignment', 'center');

    axis equal; xlim([-1.6, 1.2]); ylim([-0.9, 0.9]);
    xlabel('x (orbital center C at origin, a = 1)'); ylabel('y (units of a)');
    title(sprintf('Plucker Bitangent Decomposition at e = 0.60 (Bitangent x = %.3f)', x_bt));
    legend({'Orbital ellipse Q_{orb}', 'Egg + Ghost quartic f(x, y) = 0', 'Plucker conic Q_1 = 0', ...
            'Plucker conic Q_2 = 0', sprintf('Vertical bitangent x = -\\beta/\\alpha = %.3f', x_bt)}, 'Location', 'southwest');
    exportgraphics(fig, 'fig2_jamp_plucker_bitangent_e060.png', 'Resolution', 300);
    close(fig);
end

function plot_fig3_open_loci_and_polar()
    blue=[0,0.447,0.698]; green=[0,0.620,0.451]; verm=[0.835,0.369,0]; navy=[0.106,0.165,0.290]; orange=[0.902,0.624,0];
    fig = figure('Color', 'w', 'Position', [80, 80, 1360, 440]);

    subplot(1, 3, 1); hold on; grid on; box off;
    Mp = linspace(-3, 3, 600); nup = solve_barker(Mp);
    yp = Mp; xp = yp ./ tan(nup); xp(abs(tan(nup)) < 1e-6) = 0;
    yo = linspace(-2.5, 2.5, 400); plot(1 - yo.^2/4, yo, '--', 'Color', navy, 'LineWidth', 1.3);
    plot(xp, yp, '-', 'Color', blue, 'LineWidth', 2.1);
    plot(0, 0, 'o', 'Color', verm, 'MarkerFaceColor', verm, 'MarkerSize', 7);
    xlim([-2, 1.5]); ylim([-2.5, 2.5]);
    xlabel('x (units of q)'); ylabel('y (units of q)');
    title('Parabolic Limit (e = 1, C_\infty-rays)');
    legend({'Parabola (e = 1)', 'Parabolic locus P_{par}(M_p)', 'Focus F = (0, 0)'}, 'Location', 'southwest');

    subplot(1, 3, 2); hold on; grid on; box off;
    Mh = linspace(-3, 3, 600);
    ev_list = [1.522, 3.0]; ls_list = {'-', '--'}; col_list = {blue, green};
    for idx_e = 1:2
        ev = ev_list(idx_e);
        H = solve_kepler_hyp_vec(Mh, ev, 1e-14);
        nu = 2*atan(sqrt((ev+1)/(ev-1))*tanh(H/2));
        xh = ev*tanh(Mh)./(tan(nu)+tanh(Mh)); yh = xh.*tan(nu);
        plot(xh, yh, ls_list{idx_e}, 'Color', col_list{idx_e}, 'LineWidth', 2.0);
    end
    plot(0, 0, 'o', 'Color', verm, 'MarkerFaceColor', verm, 'MarkerSize', 7);
    plot([1.522, 3.0], [0, 0], 'o', 'Color', [0.13 0.13 0.13], 'MarkerFaceColor', [0.13 0.13 0.13], 'MarkerSize', 6);
    xlim([-1.5, 3.3]); ylim([-2.5, 2.5]);
    xlabel('x (units of |a|)'); ylabel('y (units of |a|)');
    title('Hyperbolic Loci (e > sqrt(2) Finite)');
    legend({'Hyp. locus e = 1.522', 'Hyp. locus e = 3.0', 'Focus F = (0, 0)', 'Centers C = (e, 0)'}, 'Location', 'southwest');

    subplot(1, 3, 3); hold on; grid on; box off;
    e = 1.522; b = sqrt(e^2-1); Mh0 = 0.20;
    H0 = solve_kepler_hyp_vec(Mh0, e, 1e-14);
    nu0 = 2*atan(sqrt((e+1)/(e-1))*tanh(H0/2));
    xp = e*tanh(Mh0)/(tan(nu0)+tanh(Mh0)); yp = xp*tan(nu0);
    Q_hyp = [1, 0, -e; 0, -1/b^2, 0; -e, 0, e^2-1];
    ell = Q_hyp * [xp; yp; 1];

    % Hyperbolic locus for e = 1.522
    H_l = solve_kepler_hyp_vec(Mh, e, 1e-14);
    nu_l = 2*atan(sqrt((e+1)/(e-1))*tanh(H_l/2));
    xl_h = e*tanh(Mh)./(tan(nu_l)+tanh(Mh)); yl_h = xl_h.*tan(nu_l);

    % Secant intersections B1, B2 and harmonic conjugate H_pt
    dx_s = cos(nu0); dy_s = sin(nu0);
    A_q = dx_s^2 - dy_s^2/b^2; B_q = -2*e*dx_s; C_q = e^2 - 1;
    s_roots = sort(roots([A_q, B_q, C_q]));
    B1 = [s_roots(1)*dx_s, s_roots(1)*dy_s];
    B2 = [s_roots(2)*dx_s, s_roots(2)*dy_s];
    s_H = -ell(3) / (ell(1)*dx_s + ell(2)*dy_s);
    H_pt = [s_H*dx_s, s_H*dy_s];

    yh = linspace(-2.5, 3.0, 400);
    plot(e - sqrt(1 + yh.^2/b^2), yh, '-', 'Color', blue, 'LineWidth', 2.0);
    plot(e + sqrt(1 + yh.^2/b^2), yh, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.4);
    plot(xl_h, yl_h, '-', 'Color', green, 'LineWidth', 1.8);
    s_line = linspace(-0.4, 4.2, 50);
    plot(s_line*dx_s, s_line*dy_s, '-', 'Color', [0.13 0.13 0.13], 'LineWidth', 1.1);
    xc = linspace(-0.8, 2.5, 50);
    plot(xc, -(xc - e)*tanh(Mh0), '-.', 'Color', navy, 'LineWidth', 1.3);
    plot(xc, -(ell(1)*xc + ell(3))/ell(2), '-', 'Color', verm, 'LineWidth', 2.2);
    plot(xc, -(ell(1)/ell(2))*(xc - e), ':', 'Color', orange, 'LineWidth', 1.8);

    plot(0, 0, 'o', 'Color', [0.13 0.13 0.13], 'MarkerFaceColor', [0.13 0.13 0.13], 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(-0.08, -0.25, 'F', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 10);
    plot(e, 0, 'o', 'Color', [0.13 0.13 0.13], 'MarkerFaceColor', [0.13 0.13 0.13], 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(e+0.08, -0.22, 'C', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 10);
    plot(xp, yp, 'o', 'Color', green, 'MarkerFaceColor', green, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(xp-0.25, yp+0.15, 'P', 'FontWeight', 'bold', 'Color', green, 'FontSize', 10);
    plot(B1(1), B1(2), 'o', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(B1(1)-0.22, B1(2)+0.18, 'B_1', 'FontWeight', 'bold', 'Color', blue, 'FontSize', 10);
    plot(H_pt(1), H_pt(2), 'o', 'Color', orange, 'MarkerFaceColor', orange, 'MarkerSize', 6, 'HandleVisibility', 'off');
    text(H_pt(1)+0.06, H_pt(2)+0.12, 'H', 'FontWeight', 'bold', 'Color', orange, 'FontSize', 10);
    plot(B2(1), B2(2), 'o', 'Color', [0.4 0.4 0.4], 'MarkerFaceColor', [0.4 0.4 0.4], 'MarkerSize', 5, 'HandleVisibility', 'off');

    xlim([-0.8, 3.8]); ylim([-1.4, 3.1]);
    xlabel('x (units of |a|)'); ylabel('y (units of |a|)');
    title('Polar l = Q P (e = 1.522, M_h = 0.20)');
    legend({'Physical branch (B_1)', 'Opposite branch (B_2)', 'Locus P(M_h)', ...
            'Secant (F-P-B_1-H-B_2)', 'C-ray', 'Polar l = Q P', 'Conj. diameter'}, 'Location', 'northeast');

    sgtitle('Open-Orbit Auxiliary Loci (e = 1, e > 1) and Unified l = Q P Polarity', 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig3_jamp_open_loci_and_polar.png', 'Resolution', 300);
    close(fig);
end

function plot_fig4_flyby_and_conditioning(e_fly, a_fly, tau_fly, Re, t_pts)
    blue=[0,0.447,0.698]; green=[0,0.620,0.451]; verm=[0.835,0.369,0]; sky=[0.337,0.706,0.914];
    fig = figure('Color', 'w', 'Position', [80, 80, 1280, 500]);

    subplot(1, 2, 1); hold on; grid on; box off;
    degs = [4, 6, 8, 10]; es = [1.522, 2.0, 3.0]; cols = {blue, green, verm}; mk = {'o-', 's-', '^-'};
    for j = 1:3
        rs = arrayfun(@(d) poly_svd_residual_hyp(es(j), d, 2.0, 300), degs);
        semilogy(degs, rs, mk{j}, 'Color', cols{j}, 'LineWidth', 2.0);
    end
    set(gca, 'YScale', 'log'); ylim([1e-16, 1e-3]);
    xlabel('Polynomial Degree d (|M_h| <= 2.0)'); ylabel('Unit-Norm SVD Residual max |f(x,y)|');
    title('Bounded-Window SVD Conditioning (e > sqrt(2))');
    legend({'e = 1.522', 'e = 2.0', 'e = 3.0'}, 'Location', 'northeast');

    subplot(1, 2, 2); hold on; grid on; box off;
    td = linspace(-80, 80, 400); Hd = solve_kepler_hyp_vec(td/tau_fly, e_fly, 1e-14);
    nud = 2*atan(sqrt((e_fly+1)/(e_fly-1))*tanh(Hd/2));
    rd = a_fly*(e_fly^2 - 1)./(1 + e_fly*cos(nud));
    th = linspace(0, 2*pi, 200); fill((Re/1e3)*cos(th), (Re/1e3)*sin(th), sky, 'FaceAlpha', 0.6, 'EdgeColor', 'none');
    plot(rd.*cos(nud)/1e3, rd.*sin(nud)/1e3, '-', 'Color', blue, 'LineWidth', 2.2);

    % Timestamp markers t = 0, 20, 40, 60, 80 min
    Hp = solve_kepler_hyp_vec(t_pts/tau_fly, e_fly, 1e-14);
    nup = 2*atan(sqrt((e_fly+1)/(e_fly-1))*tanh(Hp/2));
    rp = a_fly*(e_fly^2 - 1)./(1 + e_fly*cos(nup));
    xp = rp.*cos(nup)/1e3; yp = rp.*sin(nup)/1e3;
    plot(xp, yp, 'o', 'Color', verm, 'MarkerFaceColor', verm, 'MarkerSize', 7, 'HandleVisibility', 'off');
    for j = 1:numel(t_pts)
        text(xp(j)+1.2, yp(j), sprintf('t=%dm', t_pts(j)), 'FontWeight', 'bold', 'Color', verm, 'FontSize', 9);
    end

    axis equal; xlim([-22, 16]); ylim([-25, 42]);
    xlabel('Perifocal x (10^3 km)'); ylabel('Perifocal y (10^3 km)');
    title('Earth Hyperbolic Flyby Case Study (\delta = 82.1 deg)');
    legend({'Earth (R_E = 6,378 km)', 'Flyby (v_{inf} = 5.5 km/s, e = 1.522)'}, 'Location', 'southwest');

    sgtitle('Open-Orbit Polynomial Conditioning and Earth Hyperbolic Flyby Diagnostics', 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig4_jamp_flyby_tof_and_conditioning.png', 'Resolution', 300);
    close(fig);
end

function plot_fig5_rational_fits(E_tab, T1, rat, overall_max_err)
    blue=[0,0.447,0.698]; verm=[0.835,0.369,0]; green=[0,0.620,0.451];
    names={'c04','c03','c02','c21','c01','c40','c20'}; e_fine=linspace(0, 0.90, 300);
    fig = figure('Color', 'w', 'Position', [80, 80, 1400, 680]);
    for k = 1:7
        nm = names{k}; subplot(2, 4, k); hold on; grid on; box off;
        plot(e_fine, eval_single_rational_33(e_fine, rat.(nm)), '-', 'Color', blue, 'LineWidth', 2.0);
        plot(E_tab, T1.(nm), 'o', 'Color', verm, 'MarkerFaceColor', verm, 'MarkerSize', 5);
        xlabel('Eccentricity e'); ylabel(nm); title(sprintf('%s(u), u = e^2', nm));
    end
    subplot(2, 4, 8); hold on; grid on; box off;
    errs = arrayfun(@(k) max(abs(eval_single_rational_33(E_tab, rat.(names{k})) - T1.(names{k}))), 1:7);
    bar(1:7, log10(errs), 'FaceColor', green); set(gca, 'XTick', 1:7, 'XTickLabel', names);
    ylabel('log_{10} Max |Error|'); title(sprintf('Max Error = %.2e', overall_max_err));
    subplot(2, 4, 1); legend({'[3/3] Rational fit', 'Elliptical SVD'}, 'Location', 'southwest');
    sgtitle('Closed-Form [3/3] Rational Coefficients vs. Elliptical SVD Baseline (e \in [0, 0.90])', 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig5_jamp_rational_coeff_fits.png', 'Resolution', 300);
    close(fig);
end

function plot_fig6_kissing_sensitivity(e_val, M_pinch, c_pinch, nu_p_real, nu_p_trk, nu_p_ex, n_splits, n_rec)
    blue=[0,0.447,0.698]; orange=[0.902,0.624,0]; green=[0,0.620,0.451]; verm=[0.835,0.369,0];
    N = numel(M_pinch); t_phys = nan(N,1); t_ghost = nan(N,1); M_onset = nan;
    for k = 1:N
        Mk = M_pinch(k); cm = cos(Mk); sm = sin(Mk);
        rts = roots([c_pinch.c04(k)*cm^4+cm^2*sm^2+c_pinch.c40(k)*sm^4, c_pinch.c03(k)*cm^3+c_pinch.c21(k)*cm*sm^2, c_pinch.c02(k)*cm^2+c_pinch.c20(k)*sm^2, c_pinch.c01(k)*cm, 0]);
        rts = rts(abs(rts) > 1e-12); rp = sort(real(rts(abs(imag(rts)) < 1e-9 & real(rts) > 0)));
        if isempty(rp) && isnan(M_onset), M_onset = Mk; end
        t_ex = e_val*sin(nu_p_ex(k))/sin(nu_p_ex(k)-Mk);
        if numel(rp)>=2, [~,ip]=min(abs(rp-t_ex)); t_phys(k)=rp(ip); t_ghost(k)=rp(3-ip); elseif numel(rp)==1, t_phys(k)=rp(1); end
    end
    err_real = max(abs(nu_p_real - nu_p_ex), 1e-16); err_trk = max(abs(nu_p_trk - nu_p_ex), 1e-16);
    fig = figure('Color', 'w', 'Position', [100, 100, 1280, 520]);
    subplot(1, 2, 1); hold on; grid on; box off;
    plot(M_pinch, t_phys, '-', 'Color', blue, 'LineWidth', 2.2);
    plot(M_pinch, t_ghost, '--', 'Color', orange, 'LineWidth', 2.0);
    if ~isnan(M_onset), xline(M_onset, ':', 'Color', verm, 'LineWidth', 1.6); end
    xlabel('Mean Anomaly M (rad)'); ylabel('Ray Parameter t'); title('Complex Split at Kissing Pinch (e = 0.50)');
    legend({'t_{phys} (inner egg)', 't_{ghost} (outer oval)', 'Complex-split onset'}, 'Location', 'northeast');

    subplot(1, 2, 2); hold on; grid on; box off;
    semilogy(M_pinch, err_real, '-', 'Color', verm, 'LineWidth', 1.8);
    semilogy(M_pinch, err_trk,  '-', 'Color', green, 'LineWidth', 2.2);
    ylim([3e-5, 0.15]); xlabel('Mean Anomaly M (rad)'); ylabel('Error |nu - nu_exact| (rad)');
    title(sprintf('Dropout Elimination (%d/%d splits recovered)', n_rec, n_splits));
    legend({'Real-only filtering', 'Near-real tracking (|Im(t)| < 0.05)'}, 'Location', 'northeast');

    sgtitle(sprintf('Near-Real Tracking Cuts Pinch Error From %.3f rad to %.2e rad at e = 0.50 (%d/%d splits recovered)', max(abs(nu_p_real - nu_p_ex)), max(abs(nu_p_trk - nu_p_ex)), n_rec, n_splits), 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig6_jamp_kissing_oval_sensitivity.png', 'Resolution', 300);
    close(fig);
end

function plot_fig7_benchmark_in_out(E_tab, E_mid, svd_rms, svd_max, r33_in_rms, r33_in_max, r33_out_rms, r33_out_max, r22_in_rms, r22_in_max)
    ink=[0.133,0.133,0.133]; blue=[0,0.447,0.698]; orange=[0.902,0.624,0]; green=[0,0.620,0.451]; sky=[0.337,0.706,0.914];
    fig = figure('Color', 'w', 'Position', [100, 100, 1320, 520]);

    subplot(1, 2, 1); hold on; grid on; box off;
    fill([0.02, 0.35, 0.35, 0.02], [5e-11, 5e-11, 5e-2, 5e-2], sky, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    semilogy(E_tab, svd_rms, 'o-', 'Color', ink, 'LineWidth', 1.8);
    semilogy(E_tab, r33_in_rms, 's-', 'Color', blue, 'LineWidth', 2.0);
    semilogy(E_mid, r33_out_rms, 'D', 'Color', green, 'MarkerFaceColor', green);
    semilogy(E_tab, r22_in_rms, '^--', 'Color', orange, 'LineWidth', 1.6);
    xline(0.35, ':', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.3);
    set(gca, 'YScale', 'log'); xlim([0.02, 0.93]); ylim([5e-11, 5e-2]);
    xlabel('Eccentricity e'); ylabel('RMS |nu - nu_{exact}| (rad)'); title('RMS Error: In-Sample & Midpoints');

    subplot(1, 2, 2); hold on; grid on; box off;
    fill([0.02, 0.35, 0.35, 0.02], [5e-11, 5e-11, 5e-2, 5e-2], sky, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    semilogy(E_tab, svd_max, 'o-', 'Color', ink, 'LineWidth', 1.8);
    semilogy(E_tab, r33_in_max, 's-', 'Color', blue, 'LineWidth', 2.0);
    semilogy(E_mid, r33_out_max, 'D', 'Color', green, 'MarkerFaceColor', green);
    semilogy(E_tab, r22_in_max, '^--', 'Color', orange, 'LineWidth', 1.6);
    xline(0.35, ':', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.3);
    set(gca, 'YScale', 'log'); xlim([0.02, 0.93]); ylim([5e-11, 5e-2]);
    xlabel('Eccentricity e'); ylabel('Max |nu - nu_{exact}| (rad)'); title('Worst-Case Error (M in [0.02, pi - 0.02])');
    legend({'Low-e regime', 'Elliptical SVD (in-sample)', '[3/3] Rational (in-sample)', ...
            '[3/3] Rational (out-of-sample)', '[2/2] Rational (in-sample)'}, 'Location', 'southeast');

    sgtitle('[3/3] Rational Formulas Generalize Smoothly Across e \in [0.05, 0.90]', 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig7_jamp_benchmark_in_out_sample.png', 'Resolution', 300);
    close(fig);
end

function plot_fig8_extended_and_two_piece(es_ext, rms_0nr, rms_2nr, tp_rms, svd8_rms)
    blue=[0,0.447,0.698]; green=[0,0.620,0.451]; sky=[0.337,0.706,0.914];
    fig = figure('Color', 'w', 'Position', [100, 100, 1320, 520]);

    subplot(1, 2, 1); hold on; grid on; box off;
    fill([0.05, 0.90, 0.90, 0.05], [1e-16, 1e-16, 2.0, 2.0], sky, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    semilogy(es_ext, rms_0nr, 'o-', 'Color', blue, 'LineWidth', 2.1);
    semilogy(es_ext, rms_2nr, 's-', 'Color', green, 'LineWidth', 1.9);
    xline(0.90, ':', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.3);
    set(gca, 'YScale', 'log'); xlim([0, 1]); ylim([1e-16, 2.0]);
    xlabel('Orbital Eccentricity e'); ylabel('RMS |nu - nu_{exact}| (rad)');
    title('Primary [3/3] Extrapolation (0.01 < e < 0.99)');
    legend({'Fitted [0.05, 0.90] domain', 'Primary [3/3] Standalone RMS', 'Primary [3/3] + 2 NR polish RMS'}, 'Location', 'southeast');

    subplot(1, 2, 2); hold on; grid on; box off;
    fill([0.90, 0.99, 0.99, 0.90], [1e-16, 1e-16, 1.0, 1.0], sky, 'FaceAlpha', 0.16, 'EdgeColor', 'none');
    semilogy(es_ext, svd8_rms, 'k--', 'LineWidth', 1.8);
    semilogy(es_ext, tp_rms, 'o-', 'Color', blue, 'LineWidth', 2.1);
    xline(0.90, ':', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.3);
    set(gca, 'YScale', 'log'); xlim([0, 1]); ylim([1e-16, 1.0]);
    xlabel('Orbital Eccentricity e'); ylabel('RMS |nu - nu_{exact}| (rad)');
    title('Two-Piece [3/3] Split Matches SVD Floor');
    legend({'Shifted high-e branch (0.90, 0.99]', 'Per-orbit 8-col SVD floor', 'Two-piece [3/3] split'}, 'Location', 'southeast');

    sgtitle('Extended Eccentricity Domain (0.01 <= e <= 0.99): Primary Extrapolation vs. Two-Piece [3/3] Split', 'FontWeight', 'bold', 'FontSize', 12);
    exportgraphics(fig, 'fig8_jamp_extended_and_two_piece.png', 'Resolution', 300);
    close(fig);
end


% =========================================================================
% TABLE EXPORT SUITE (TABLES 1-9 -> CSV + jamp_generated_tables.tex)
% =========================================================================
function export_all_jamp_tables(E_tab, T1, rat, e_fly, a_fly, tau_fly, t_fly, ...
        es_ext, Ms_b, rms_0nr, rms_2nr, tp_rms, svd8_rms)

    fprintf('EXPORTING ALL 9 PAPER TABLES (CSV + jamp_generated_tables.tex)...\n');
    tex_fid = fopen('jamp_generated_tables.tex', 'w');
    fprintf(tex_fid, '%% Auto-generated tables for keplerian-egg-jamp (Tables 1-9)\n\n');

    % --- TABLE 1: Earth Hyperbolic Flyby Kinematics ---
    Mh_fly = t_fly / tau_fly;
    H_fly = solve_kepler_hyp_vec(Mh_fly, e_fly, 1e-14);
    nu_fly = 2.0 * atan(sqrt((e_fly + 1) / (e_fly - 1)) * tanh(H_fly / 2));
    r_fly = a_fly * (e_fly^2 - 1) ./ (1 + e_fly * cos(nu_fly));
    xP_fly = zeros(size(t_fly)); yP_fly = zeros(size(t_fly));
    for j = 1:numel(t_fly)
        if abs(Mh_fly(j)) < 1e-12
            xP_fly(j) = e_fly * (e_fly - 1) / (e_fly - 1 + sqrt((e_fly + 1) / (e_fly - 1)));
            yP_fly(j) = 0.0;
        else
            xP_fly(j) = e_fly * tanh(Mh_fly(j)) / (tan(nu_fly(j)) + tanh(Mh_fly(j)));
            yP_fly(j) = xP_fly(j) * tan(nu_fly(j));
        end
    end

    fid = fopen('table1_flyby_kinematics.csv', 'w');
    fprintf(fid, 't_min,M_h,H,nu_deg,r_km,x_P,y_P\n');
    fprintf(tex_fid, '%% Table 1\n\\begin{tabular}{@{}ccccccc@{}}\n\\toprule\n');
    fprintf(tex_fid, '$t$ (min) & $M_h = t/\\tau$ & $H$ & $\\nu(t)$ (deg) & $r(t)$ (km) & $x_P$ & $y_P$ \\\\\n\\midrule\n');
    for j = 1:numel(t_fly)
        fprintf(fid, '%.1f,%.4f,%.4f,%.3f,%.2f,%.4f,%.4f\n', ...
            t_fly(j), Mh_fly(j), H_fly(j), rad2deg(nu_fly(j)), r_fly(j), xP_fly(j), yP_fly(j));
        fprintf(tex_fid, '$%.1f$ & $%.4f$ & $%.4f$ & $%.3f$ & $%.2f$ & $%+.4f$ & $%.4f$ \\\\\n', ...
            t_fly(j), Mh_fly(j), H_fly(j), rad2deg(nu_fly(j)), r_fly(j), xP_fly(j), yP_fly(j));
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 2: Flyby Polar Cross-Ratio & Bounded-Window SVD Errors ---
    [~, V4] = poly_svd_fit_hyp(e_fly, 4, 2.0, 300);
    [~, V8] = poly_svd_fit_hyp(e_fly, 8, 2.0, 300);
    cr_fly = zeros(size(t_fly)); err4_fly = zeros(size(t_fly)); err8_fly = zeros(size(t_fly));
    for j = 1:numel(t_fly)
        if abs(Mh_fly(j)) < 1e-12
            cr_fly(j) = -1.0;
            err4_fly(j) = 0.0;
            err8_fly(j) = 0.0;
        else
            [cr_fly(j), ~] = verify_hyperbolic_polar(e_fly, Mh_fly(j));
            nu4 = solve_hyp_cray_poly(e_fly, Mh_fly(j), 4, V4, nu_fly(j));
            nu8 = solve_hyp_cray_poly(e_fly, Mh_fly(j), 8, V8, nu_fly(j));
            err4_fly(j) = abs(nu4 - nu_fly(j));
            err8_fly(j) = abs(nu8 - nu_fly(j));
        end
    end

    fid = fopen('table2_flyby_diagnostics.csv', 'w');
    fprintf(fid, 't_min,CR_P_H_B1_B2,abs_dnu_deg4_rad,abs_dnu_deg8_rad\n');
    fprintf(tex_fid, '%% Table 2\n\\begin{tabular}{@{}ccc@{}}\n\\toprule\n');
    fprintf(tex_fid, '$t$ (min) & $\\mathrm{CR}(P, H; B_1, B_2)$ & $|\\Delta\\nu|_4$ / $|\\Delta\\nu|_8$ (rad) \\\\\n\\midrule\n');
    for j = 1:numel(t_fly)
        fprintf(fid, '%.1f,%.10f,%.3e,%.3e\n', t_fly(j), cr_fly(j), err4_fly(j), err8_fly(j));
        fprintf(tex_fid, '$%.1f$ & $%.10f$ & $%.2e$ / $%.2e$ \\\\\n', t_fly(j), cr_fly(j), err4_fly(j), err8_fly(j));
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 3: [3/3] Rational Fit Accuracy & Nearest Pole ---
    names = {'c04','c03','c02','c21','c01','c40','c20'};
    par_str = {'Even','Odd ($\\times e$)','Even','Odd ($\\times e$)','Odd ($\\times e$)','Even','Even'};
    par_csv = {'Even','Odd (x e)','Even','Odd (x e)','Odd (x e)','Even','Even'};
    fid = fopen('table3_rat33_accuracy.csv', 'w');
    fprintf(fid, 'Coeff,Parity,Max_Error_vs_SVD,Nearest_Pole_e_pole\n');
    fprintf(tex_fid, '%% Table 3\n\\begin{tabular}{@{}llcc@{}}\n\\toprule\n');
    fprintf(tex_fid, 'Coeff. & Parity & Max Error vs.\\ SVD & Nearest Pole $e_{\\mathrm{pole}}$ \\\\\n\\midrule\n');
    for k = 1:numel(names)
        nm = names{k};
        err_k = max(abs(eval_single_rational_33(E_tab, rat.(nm)) - T1.(nm)));
        b = rat.(nm).b;
        u_rts = roots([b(3), b(2), b(1), 1.0]);
        u_pos = real(u_rts(abs(imag(u_rts)) < 1e-9 & real(u_rts) > 0));
        e_pole = min(sqrt(u_pos));
        fprintf(fid, '%s,%s,%.3e,%.3f\n', nm, par_csv{k}, err_k, e_pole);
        fprintf(tex_fid, '$c_{%s}$ & %s & $%.2e$ & $%.3f$ \\\\\n', nm(2:end), par_str{k}, err_k, e_pole);
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 4: Compact [2/2] Rational Parameters ---
    r22_p = [
        0.499859,  8.467852, -7.778851, 17.240916, -7.866226;
       -1.495182,  0.792406,  0.498924,  0.887505, -0.940988;
       -0.124892,  0.880087, -0.728363,  0.402099, -1.035814;
       -1.495398, -0.113168,  1.013744,  0.935586, -1.554818;
        0.280080, -0.173363, -0.104554,  1.650096, -0.078330;
        0.500164,  1.429497, -0.468683,  2.532308, -3.384698;
       -0.124989,  0.037750,  0.058364,  0.667097, -0.977954
    ];
    c22_vals = eval_rational_22_vec(E_tab);
    par_eo = {'E','O','E','O','O','E','E'};
    fid = fopen('table4_rat22_params.csv', 'w');
    fprintf(fid, 'Coeff,Par,a0,a1,a2,b1,b2,Max_Err\n');
    fprintf(tex_fid, '%% Table 4\n\\begin{tabular}{@{}llcccccc@{}}\n\\toprule\n');
    fprintf(tex_fid, 'Coeff. & Par. & $a_0$ & $a_1$ & $a_2$ & $b_1$ & $b_2$ & Max Err \\\\\n\\midrule\n');
    for k = 1:numel(names)
        nm = names{k};
        err22 = max(abs(c22_vals.(nm) - T1.(nm)));
        fprintf(fid, '%s,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e\n', ...
            nm, par_eo{k}, r22_p(k,1), r22_p(k,2), r22_p(k,3), r22_p(k,4), r22_p(k,5), err22);
        fprintf(tex_fid, '$c_{%s}$ & %s & $%+.6f$ & $%+.6f$ & $%+.6f$ & $%+.6f$ & $%+.6f$ & $%.2e$ \\\\\n', ...
            nm(2:end), par_eo{k}, r22_p(k,1), r22_p(k,2), r22_p(k,3), r22_p(k,4), r22_p(k,5), err22);
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 5: Worked Example at e = 0.60 ---
    c60 = eval_rational_33_vec(0.60, rat);
    all9 = {'c04','c03','c22','c02','c21','c01','c40','c20','c00'};
    fid = fopen('table5_e060_example.csv', 'w');
    fprintf(fid, 'Coeff,Rational_33,Original_SVD,Abs_Diff\n');
    fprintf(tex_fid, '%% Table 5\n\\begin{tabular}{@{}lccc@{}}\n\\toprule\n');
    fprintf(tex_fid, 'Coefficient & $[3/3]$ Formula & Original SVD & $|\\text{Difference}|$ \\\\\n\\midrule\n');
    for k = 1:numel(all9)
        nm = all9{k};
        v_r = c60.(nm);
        if strcmp(nm, 'c22'), v_s = 1.0; else, v_s = T1.(nm)(7); end
        diff_k = abs(v_r - v_s);
        fprintf(fid, '%s,%.9f,%.9f,%.3e\n', nm, v_r, v_s, diff_k);
        fprintf(tex_fid, '$c_{%s}$ & $%+.9f$ & $%+.9f$ & $%.2e$ \\\\\n', nm(2:end), v_r, v_s, diff_k);
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 6: Physical-to-Ghost Root Gap Across Eccentricity ---
    Ms_gap = linspace(0.02, pi - 0.02, 2000)';
    cm_g = cos(Ms_gap); sm_g = sin(Ms_gap);
    fid = fopen('table6_root_gap.csv', 'w');
    fprintf(fid, 'e,Min_Gap_dt_min,Location_M_rad,Split_Pts,Max_Im_t\n');
    fprintf(tex_fid, '%% Table 6\n\\begin{tabular}{@{}ccccc@{}}\n\\toprule\n');
    fprintf(tex_fid, '$e$ & Min Gap $\\Delta t_{\\min}$ & Location $M$ (rad) & Split Pts & Max $|\\Im(t)|$ \\\\\n\\midrule\n');
    for k = 1:numel(E_tab)
        p4 = T1.c04(k)*(cm_g.^4) + (cm_g.^2).*(sm_g.^2) + T1.c40(k)*(sm_g.^4);
        p3 = T1.c03(k)*(cm_g.^3) + T1.c21(k)*cm_g.*(sm_g.^2);
        p2 = T1.c02(k)*(cm_g.^2) + T1.c20(k)*(sm_g.^2);
        p1 = T1.c01(k)*cm_g;
        min_gap = inf; loc_M = Ms_gap(1); n_sp = 0; max_im = 0.0;
        for m = 1:numel(Ms_gap)
            rts = roots([p4(m), p3(m), p2(m), p1(m), 0.0]);
            rts = rts(abs(rts) > 1e-12);
            rp = sort(real(rts(abs(imag(rts)) < 1e-9 & real(rts) > 0)));
            if numel(rp) >= 2
                gap = rp(2) - rp(1);
                if gap < min_gap, min_gap = gap; loc_M = Ms_gap(m); end
            elseif isempty(rp)
                n_sp = n_sp + 1;
                nr = rts(real(rts) > 0 & abs(imag(rts)) < 0.05);
                if ~isempty(nr), max_im = max(max_im, max(abs(imag(nr)))); end
            end
        end
        fprintf(fid, '%.2f,%.6f,%.4f,%d,%.6f\n', E_tab(k), min_gap, loc_M, n_sp, max_im);
        fprintf(tex_fid, '$%.2f$ & $%.6f$ & $%.4f$ & $%d$ & $%.6f$ \\\\\n', E_tab(k), min_gap, loc_M, n_sp, max_im);
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 7: Extended Domain Extrapolation (0.01 <= e <= 0.99) ---
    idx_t7 = [1, 5, 10, 15, 16, 18, 22];
    dom_t7 = {'extrap.', 'fitted', 'fitted', 'fitted', 'extrap.', 'extrap.', 'extrap.'};
    fid = fopen('table7_extended_range.csv', 'w');
    fprintf(fid, 'e,Domain,Standalone_RMS_rad,Standalone_Max_rad,Plus2NR_RMS_rad,c40_u\n');
    fprintf(tex_fid, '%% Table 7\n\\begin{tabular}{@{}clcccc@{}}\n\\toprule\n');
    fprintf(tex_fid, '$e$ & Domain & Standalone RMS & Standalone Max & $+2\\text{ NR}$ RMS & $c_{40}(u)$ \\\\\n\\midrule\n');
    for j = 1:numel(idx_t7)
        ie = idx_t7(j); ev = es_ext(ie);
        ce = eval_rational_33_vec(ev*ones(size(Ms_b)), rat);
        [nu0, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), ce, true);
        E_ex = solve_kepler_nr_vec(Ms_b, ev*ones(size(Ms_b)), 1e-15);
        nu_ex = 2.0 * atan2(sqrt(1 + ev).*sin(E_ex/2), sqrt(1 - ev).*cos(E_ex/2));
        max0 = max(abs(nu0 - nu_ex));
        fprintf(fid, '%.2f,%s,%.3e,%.3e,%.3e,%.4f\n', ev, dom_t7{j}, rms_0nr(ie), max0, rms_2nr(ie), ce.c40(1));
        fprintf(tex_fid, '$%.2f$ & %s & $%.2e$ & $%.2e$ & $%.2e$ & $%.4f$ \\\\\n', ...
            ev, dom_t7{j}, rms_0nr(ie), max0, rms_2nr(ie), ce.c40(1));
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 8: High-Eccentricity [3/3] Branch Parameters (0.90 < e <= 0.99) ---
    e_hi = linspace(0.88, 0.99, 25);
    c_hi_eval = eval_rational_33_high_e_vec(e_hi);
    svd_hi = cell(1, numel(e_hi));
    for m = 1:numel(e_hi), svd_hi{m} = svd_8col_coeffs_single(e_hi(m)); end
    hi_p = [
        0.255902, -0.489846,  0.276061, -0.039188, -1.536650,  0.548130,  0.008520;
       -0.538469,  1.039765, -0.594818,  0.087009, -1.539871,  0.526796,  0.033076;
        0.181452, -0.186739, -0.074310,  0.084797, -1.037324, -0.256648,  0.324875;
       -1.263334,  1.013983,  0.635710, -0.478209, -0.922220, -0.526141,  0.479162;
        0.038930, -0.090250,  0.067741, -0.016250, -1.418558,  0.374429,  0.070184;
        1.411688, -0.998926, -0.233397,  0.106683, -1.420961,  0.266945,  0.174016;
       -0.064989,  0.123005, -0.070582,  0.011434, -1.645681,  0.718228, -0.052547
    ];
    fid = fopen('table8_high_e_33_params.csv', 'w');
    fprintf(fid, 'Coeff,a0,a1,a2,a3,b1,b2,b3,Max_Err\n');
    fprintf(tex_fid, '%% Table 8\n\\begin{tabular}{@{}lcccccccc@{}}\n\\toprule\n');
    fprintf(tex_fid, 'Coeff. & $a_0$ & $a_1$ & $a_2$ & $a_3$ & $b_1$ & $b_2$ & $b_3$ & Max Err \\\\\n\\midrule\n');
    for k = 1:numel(names)
        nm = names{k};
        ref_v = cellfun(@(s) s.(nm), svd_hi);
        err_hi = max(abs(c_hi_eval.(nm) - ref_v));
        fprintf(fid, '%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.3e\n', ...
            nm, hi_p(k,1), hi_p(k,2), hi_p(k,3), hi_p(k,4), hi_p(k,5), hi_p(k,6), hi_p(k,7), err_hi);
        fprintf(tex_fid, '$c_{%s}$ & $%+.4f$ & $%+.4f$ & $%+.4f$ & $%+.4f$ & $%+.4f$ & $%+.4f$ & $%+.4f$ & $%.1e$ \\\\\n', ...
            nm(2:end), hi_p(k,1), hi_p(k,2), hi_p(k,3), hi_p(k,4), hi_p(k,5), hi_p(k,6), hi_p(k,7), err_hi);
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');

    % --- TABLE 9: Two-Piece [3/3] vs. Global [4/4] and [5/5] ---
    e_train = linspace(0.01, 0.99, 50)';
    svd_tr = zeros(numel(e_train), 7);
    for m = 1:numel(e_train)
        cs = svd_8col_coeffs_single(e_train(m));
        for k = 1:7, svd_tr(m, k) = cs.(names{k}); end
    end
    g44 = fit_global_rational_polefree(e_train, svd_tr, 4);
    g55 = fit_global_rational_polefree(e_train, svd_tr, 5);

    idx_t9 = [1, 10, 15, 18, 22];
    fid = fopen('table9_two_piece_vs_global.csv', 'w');
    fprintf(fid, 'e,Metric,SVD_8Col_Floor,Two_Piece_33,Global_44,Global_55\n');
    fprintf(tex_fid, '%% Table 9\n\\begin{tabular}{@{}cccccc@{}}\n\\toprule\n');
    fprintf(tex_fid, '$e$ & Metric & 8-Col SVD Floor & Two-Piece $[3/3]$ & Global $[4/4]$ & Global $[5/5]$ \\\\\n\\midrule\n');
    for j = 1:numel(idx_t9)
        ie = idx_t9(j); ev = es_ext(ie);
        E_ex = solve_kepler_nr_vec(Ms_b, ev*ones(size(Ms_b)), 1e-15);
        nu_ex = 2.0 * atan2(sqrt(1 + ev).*sin(E_ex/2), sqrt(1 - ev).*cos(E_ex/2));

        cs8 = svd_8col_coeffs_single(ev);
        cs8_v = struct('c04', cs8.c04*ones(size(Ms_b)), 'c03', cs8.c03*ones(size(Ms_b)), ...
                       'c02', cs8.c02*ones(size(Ms_b)), 'c21', cs8.c21*ones(size(Ms_b)), ...
                       'c01', cs8.c01*ones(size(Ms_b)), 'c40', cs8.c40*ones(size(Ms_b)), ...
                       'c20', cs8.c20*ones(size(Ms_b)), 'c00', zeros(size(Ms_b)), 'c22', ones(size(Ms_b)));
        [nus8, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), cs8_v, true);
        s8_rms = sqrt(mean((nus8 - nu_ex).^2)); s8_max = max(abs(nus8 - nu_ex));

        if ev <= 0.90, ctp = eval_rational_33_vec(ev*ones(size(Ms_b)), rat);
        else, ctp = eval_rational_33_high_e_vec(ev*ones(size(Ms_b))); end
        [nutp, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), ctp, true);
        tp_r = sqrt(mean((nutp - nu_ex).^2)); tp_m = max(abs(nutp - nu_ex));

        c44 = eval_global_rational_vec(ev*ones(size(Ms_b)), g44, 4);
        [nu44, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), c44, true);
        g4_r = sqrt(mean((nu44 - nu_ex).^2)); g4_m = max(abs(nu44 - nu_ex));

        c55 = eval_global_rational_vec(ev*ones(size(Ms_b)), g55, 5);
        [nu55, ~, ~] = solve_egg_rays_quartic(Ms_b, ev*ones(size(Ms_b)), c55, true);
        g5_r = sqrt(mean((nu55 - nu_ex).^2)); g5_m = max(abs(nu55 - nu_ex));

        fprintf(fid, '%.2f,RMS,%.3e,%.3e,%.3e,%.3e\n', ev, s8_rms, tp_r, g4_r, g5_r);
        fprintf(fid, '%.2f,Max,%.3e,%.3e,%.3e,%.3e\n', ev, s8_max, tp_m, g4_m, g5_m);
        fprintf(tex_fid, '$%.2f$ & RMS & $%.2e$ & $%.2e$ & $%.2e$ & $%.2e$ \\\\\n', ev, s8_rms, tp_r, g4_r, g5_r);
        fprintf(tex_fid, '       & Max & $%.2e$ & $%.2e$ & $%.2e$ & $%.2e$ \\\\\n', s8_max, tp_m, g4_m, g5_m);
        if j < numel(idx_t9), fprintf(tex_fid, '\\addlinespace[3pt]\n'); end
    end
    fclose(fid);
    fprintf(tex_fid, '\\bottomrule\n\\end{tabular}\n\n');
    fclose(tex_fid);

    fprintf('   Exported table1_flyby_kinematics.csv ... table9_two_piece_vs_global.csv and jamp_generated_tables.tex.\n\n');
end

function [res, V] = poly_svd_fit_hyp(e, deg, M_max, n_pts)
    Mh = linspace(-M_max, M_max, n_pts)';
    H = solve_kepler_hyp_vec(Mh, e, 1e-14);
    nu = 2.0 * atan(sqrt((e+1)/(e-1)) * tanh(H/2));
    xp = e * tanh(Mh) ./ (tan(nu) + tanh(Mh));
    yp = xp .* tan(nu);
    R = [];
    for d = deg:-1:0
        for j = 0:d
            R = [R, (xp.^(d - j)) .* (yp.^j)]; %#ok<AGROW>
        end
    end
    [~, ~, V] = svd(R, 'econ');
    res = max(abs(R * V(:, end)));
end

function nu_best = solve_hyp_cray_poly(e, Mh0, deg, V, nu_ref)
    v = V(:, end);
    th = tanh(Mh0);
    t_g = linspace(0.05, 5.0, 200);
    x_g = e - t_g; y_g = t_g * th;
    vals = zeros(size(x_g));
    idx = 1;
    for d = deg:-1:0
        for j = 0:d
            vals = vals + v(idx) * (x_g.^(d - j)) .* (y_g.^j);
            idx = idx + 1;
        end
    end
    % Refine sign changes
    nu_best = nu_ref; best_err = inf;
    for m = 1:(numel(t_g)-1)
        if vals(m) * vals(m+1) <= 0
            tl = t_g(m); tr = t_g(m+1);
            for it = 1:40
                tm = 0.5*(tl + tr); xm = e - tm; ym = tm * th;
                vm = 0; ii = 1;
                for d = deg:-1:0
                    for j = 0:d, vm = vm + v(ii)*(xm^(d-j))*(ym^j); ii = ii + 1; end
                end
                if vals(m) * vm <= 0, tr = tm; else, tl = tm; end
            end
            tm = 0.5*(tl + tr); xm = e - tm; ym = tm * th;
            nuc = atan2(ym, xm);
            if abs(nuc - nu_ref) < best_err
                best_err = abs(nuc - nu_ref); nu_best = nuc;
            end
        end
    end
end

function rat_g = fit_global_rational_polefree(e_grid, svd_mat, deg)
    names = {'c04','c03','c02','c21','c01','c40','c20'};
    is_even = [true, false, true, false, false, true, true];
    u = e_grid.^2;
    u_dense = linspace(0, 0.99^2, 200)';
    rat_g = struct();
    for k = 1:7
        nm = names{k};
        c_targ = svd_mat(:, k);
        if is_even(k), s_fit = ones(size(e_grid)); else, s_fit = e_grid; end
        y_fit = c_targ ./ s_fit;
        p = zeros(2*deg + 1, 1);
        p(1:(deg+1)) = flipud(polyfit(u, y_fit, deg)');
        lambda = 1e-6;
        for iter = 1:120
            a = p(1:(deg+1)); b = p((deg+2):end);
            num = zeros(size(u)); den = ones(size(u));
            for j = 0:deg, num = num + a(j+1)*(u.^j); end
            for j = 1:deg, den = den + b(j)*(u.^j); end
            r = s_fit .* (num ./ den) - c_targ;
            den_d = ones(size(u_dense));
            for j = 1:deg, den_d = den_d + b(j)*(u_dense.^j); end
            viol = max(0.015 - den_d, 0.0);
            cost = norm(r)^2 + 100.0 * norm(viol)^2;
            J = zeros(numel(u) + numel(u_dense), 2*deg + 1);
            for j = 0:deg, J(1:numel(u), j+1) = s_fit .* (u.^j) ./ den; end
            for j = 1:deg
                J(1:numel(u), deg+1+j) = -s_fit .* num .* (u.^j) ./ (den.^2);
                mask = (den_d < 0.015);
                J(numel(u) + find(mask), deg+1+j) = -10.0 * (u_dense(mask).^j);
            end
            r_all = [r; 10.0 * viol];
            dp = -(J'*J + lambda*eye(2*deg+1)) \ (J'*r_all);
            p_new = p + dp;
            an = p_new(1:(deg+1)); bn = p_new((deg+2):end);
            num_n = zeros(size(u)); den_n = ones(size(u));
            for j = 0:deg, num_n = num_n + an(j+1)*(u.^j); end
            for j = 1:deg, den_n = den_n + bn(j)*(u.^j); end
            den_dn = ones(size(u_dense));
            for j = 1:deg, den_dn = den_dn + bn(j)*(u_dense.^j); end
            cost_n = norm(s_fit.*(num_n./den_n) - c_targ)^2 + 100.0*norm(max(0.015 - den_dn, 0.0))^2;
            if cost_n <= cost
                p = p_new; lambda = max(lambda * 0.5, 1e-12);
                if norm(dp) < 1e-12, break; end
            else
                lambda = lambda * 10.0;
            end
        end
        rat_g.(nm).a = p(1:(deg+1)); rat_g.(nm).b = p((deg+2):end); rat_g.(nm).even = is_even(k);
    end
end

function c = eval_global_rational_vec(e, rat_g, deg)
    u = e.^2; c.c22 = ones(size(e)); c.c00 = zeros(size(e));
    names = {'c04','c03','c02','c21','c01','c40','c20'};
    for k = 1:7
        nm = names{k}; a = rat_g.(nm).a; b = rat_g.(nm).b;
        num = zeros(size(u)); den = ones(size(u));
        for j = 0:deg, num = num + a(j+1)*(u.^j); end
        for j = 1:deg, den = den + b(j)*(u.^j); end
        if rat_g.(nm).even, c.(nm) = num ./ den; else, c.(nm) = e .* (num ./ den); end
    end
end
