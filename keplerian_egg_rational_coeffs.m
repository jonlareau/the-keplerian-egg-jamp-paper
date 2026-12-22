function [c, C15] = keplerian_egg_rational_coeffs(e, use_two_piece)
% KEPLERIAN_EGG_RATIONAL_COEFFS  Closed-form [3/3] rational quartic coefficients
% for the Keplerian egg locus (0 <= e <= 0.99).
%
%   c = KEPLERIAN_EGG_RATIONAL_COEFFS(e)
%   c = KEPLERIAN_EGG_RATIONAL_COEFFS(e, use_two_piece)
%   [c, C15] = KEPLERIAN_EGG_RATIONAL_COEFFS(...)
%
% Evaluates the 15 normalized coefficients (c22 = 1) of the degree-4
% Keplerian egg quartic f(x, y) = 0 in center-referenced perifocal
% coordinates (a = 1, center C = (0, 0), focus F = (e, 0)) without
% per-eccentricity SVD setup.
%
% Inputs:
%   e             - Scalar, vector, or N-D array of orbital eccentricities
%                   in [0, 1).
%   use_two_piece - Logical flag (default: true). When true, uses the
%                   primary [3/3] rational formulas in u = e^2 for
%                   0 <= e <= 0.90 and switches element-wise to the
%                   shifted high-eccentricity [3/3] branch in
%                   w = (e^2 - 0.88^2) / (0.99^2 - 0.88^2) for
%                   0.90 < e <= 0.99. Set to false to evaluate the
%                   primary [3/3] branch across all e.
%
% Outputs:
%   c   - Struct containing all 15 quartic coefficients, each matching size(e):
%           c.c04, c.c13, c.c03, c.c22, c.c12, c.c02, c.c31, c.c21,
%           c.c11, c.c01, c.c40, c.c30, c.c20, c.c10, c.c00
%         where c22 = 1, c00 = 0, and the six odd-y terms (c13, c12, c31,
%         c11, c30, c10) are identically zero by apsidal symmetry.
%   C15 - Optional numel(e)-by-15 matrix of coefficients in standard order:
%         [c04, c13, c03, c22, c12, c02, c31, c21, c11, c01, c40, c30, c20, c10, c00].
%
% Example:
%   c = keplerian_egg_rational_coeffs([0.05, 0.60, 0.95]);
%
% Reference:
%   J. J. Lareau, "The Keplerian Egg and its Projective Geometry Across Elliptical, Parabolic,
%   and Hyperbolic Orbits" (2026).

    if nargin < 2 || isempty(use_two_piece)
        use_two_piece = true;
    end

    if ~isnumeric(e) || ~isreal(e)
        error('keplerian_egg_rational_coeffs:InvalidInput', ...
              'Eccentricity e must be a real numeric array.');
    end
    if any(e(:) < 0) || any(e(:) >= 1)
        error('keplerian_egg_rational_coeffs:OutOfRange', ...
              'Eccentricity e must satisfy 0 <= e < 1 for elliptical orbits.');
    end

    sz = size(e);
    z  = zeros(sz, 'like', e);
    o  = ones(sz, 'like', e);

    % Initialize all 15 coefficients (c22 = 1, c00 = 0, odd-y terms = 0)
    c.c04 = z;  c.c13 = z;  c.c03 = z;  c.c22 = o;  c.c12 = z;
    c.c02 = z;  c.c31 = z;  c.c21 = z;  c.c11 = z;  c.c01 = z;
    c.c40 = z;  c.c30 = z;  c.c20 = z;  c.c10 = z;  c.c00 = z;

    if use_two_piece
        hi = (e > 0.90);
        lo = ~hi;
    else
        hi = false(sz);
        lo = true(sz);
    end

    % Primary [3/3] branch in u = e^2 (0 <= e <= 0.90)
    if any(lo(:))
        elo = e(lo);
        u   = elo .^ 2;
        c.c04(lo) = eval_r33(u, [ 0.500000,  0.221215, -1.265975,  0.569565], [ 0.799288, -1.709732,  0.249198]);
        c.c03(lo) = elo .* eval_r33(u, [-1.495338,  1.102118,  0.967098, -0.625620], [ 0.689448, -1.645467,  0.283492]);
        c.c02(lo) = eval_r33(u, [-0.125002,  0.677456,  0.690887, -1.117068], [ 2.099237, -0.625511, -1.180068]);
        c.c21(lo) = elo .* eval_r33(u, [-1.495338,  1.155590,  0.950880, -0.659364], [ 0.083884, -2.207400,  1.146045]);
        c.c01(lo) = elo .* eval_r33(u, [ 0.280085, -0.363031, -0.042699,  0.125612], [ 0.974724, -1.415812, -0.120367]);
        c.c40(lo) = eval_r33(u, [ 0.500000,  0.209655, -0.523503,  0.023355], [ 0.062421, -2.263905,  1.210093]);
        c.c20(lo) = eval_r33(u, [-0.125000,  0.020506,  0.118309, -0.030577], [ 0.812232, -1.401472,  0.027408]);
    end

    % Shifted high-eccentricity [3/3] branch in w (0.90 < e <= 0.99)
    if any(hi(:))
        ehi = e(hi);
        w   = (ehi .^ 2 - 0.88^2) ./ (0.99^2 - 0.88^2);
        c.c04(hi) = eval_r33(w, [ 0.255902, -0.489846,  0.276061, -0.039188], [-1.536650,  0.548130,  0.008520]);
        c.c03(hi) = ehi .* eval_r33(w, [-0.538469,  1.039765, -0.594818,  0.087009], [-1.539871,  0.526796,  0.033076]);
        c.c02(hi) = eval_r33(w, [ 0.181452, -0.186739, -0.074310,  0.084797], [-1.037324, -0.256648,  0.324875]);
        c.c21(hi) = ehi .* eval_r33(w, [-1.263334,  1.013983,  0.635710, -0.478209], [-0.922220, -0.526141,  0.479162]);
        c.c01(hi) = ehi .* eval_r33(w, [ 0.038930, -0.090250,  0.067741, -0.016250], [-1.418558,  0.374429,  0.070184]);
        c.c40(hi) = eval_r33(w, [ 1.411688, -0.998926, -0.233397,  0.106683], [-1.420961,  0.266945,  0.174016]);
        c.c20(hi) = eval_r33(w, [-0.064989,  0.123005, -0.070582,  0.011434], [-1.645681,  0.718228, -0.052547]);
    end

    if nargout > 1
        C15 = [c.c04(:), c.c13(:), c.c03(:), c.c22(:), c.c12(:), ...
               c.c02(:), c.c31(:), c.c21(:), c.c11(:), c.c01(:), ...
               c.c40(:), c.c30(:), c.c20(:), c.c10(:), c.c00(:)];
    end
end

function val = eval_r33(x, a, b)
% EVAL_R33  Horner evaluation of [3/3] rational form P3(x) / Q3(x).
    num = ((a(4) .* x + a(3)) .* x + a(2)) .* x + a(1);
    den = ((b(3) .* x + b(2)) .* x + b(1)) .* x + 1.0;
    val = num ./ den;
end
