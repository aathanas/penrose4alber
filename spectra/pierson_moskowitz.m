function sp = pierson_moskowitz(options)
%% Pierson-Moskowitz spectrum of a fully developed sea: JONSWAP with gamma = 1.
%
%  sp = pierson_moskowitz('Hs', 5, 'Tp', 11);
%  sp = pierson_moskowitz('alpha', 0.0081, 'k0', 0.03);
%
%  See jonswap for the parameters.

arguments
    options.alpha  double = []
    options.Hs     double = []
    options.k0     double = []
    options.Tp     double = []
    options.cutoff (1,2) double {mustBePositive} = [3 5]
end

sp = jonswap('alpha', options.alpha, 'Hs', options.Hs, 'gamma', 1, 'k0', options.k0, ...
             'Tp', options.Tp, 'cutoff', options.cutoff);
sp.name = 'pierson_moskowitz';
sp.text = sprintf('Pierson-Moskowitz spectrum with alpha = %.4g', sp.alpha);

end
