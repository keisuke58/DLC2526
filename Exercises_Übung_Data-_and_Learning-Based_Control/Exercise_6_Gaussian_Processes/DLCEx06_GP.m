% ---------------------------------------------------------------------
%
% DLC exercise on learning functions with Gaussian process regression
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx06_GP (xs,n)
%
%   xs:      Column vector of inputs for prediction
%            Default xs = (-10:0.1:10)'
%    n:      Number of training points
%            Default n = 50
%
% ---------------------------------------------------------------------
%
% (c) 2026 Torsten Lilge & Mingzhou Yin, Institut für Regelungstechnik
%                                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx06_GP (varargin)

  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  f = 0;%?                        % anonymous function to be learned

  % Default values
  xs = 0;%?                       % column vector of inputs for prediction
  n = 0;%?                        % number of training points

  % Arguments from the user
  if nargin > 0
    xs = varargin{1};             % first arg: xs
    if nargin > 1
      n = varargin{2};            % second arg: n
      if nargin > 2
        warning ('only 2 arguments expected, ignoring the rest');
      end
    end
  end

  sigma_w = 0;%?                  % standard deviation of measurement error

  
  % -------------------------------------------------------------------
  % Gaussian process regression
  % -------------------------------------------------------------------

  rng (1,'twister');              % set the random number generator

  % Training data
  x = 0;%?                        % random input subject to uniform distribution in (-10, 10)
  y = 0;%?                              % obtain noisy measurements

  % Hyperparameter optimization
  % Anonymous function of the -log_marginal_likelihood
  f_hyper = 0;%?
  
  % Solve for theta_opt by fmincon
  theta_opt = 0;%?

  % Matrix of all theta values to be tested
  theta = [1 1; 1 0.5; 1 3; 10 1; theta_opt'];

  for ii = 1:5
    sig_eta2 = theta(ii,1);
    l = theta(ii,2);

    % Compute the posterior distribution
    K_x_x   = 0;%?                                          % prior covariance of measurements
    K_xs_x  = 0;%?                                % prior cross-covariance
    K_xs_xs = 0;%?                                % prior covariance of prediction points
    m = 0;%?                                      % posterior mean
    K = 0;%?                                      % posterior covariance

    % Compute standard deviations of posterior predictions for drawing a two
    % standard deviation bound around the mean.
    sigma_s = 0;%?

    N = 3;                        % number of samples to generate
    ys = 0;%?                     % generate samples by mvnrnd

    % Plots
    figure (ii)
    clf ();
    hold on;
    leg = {'\pm 2\sigma range of prediction' 'True function values' 'Mean prediction' 'Measured values' 'Samples of posterior prediction'};
    fill ([xs ; flip(xs)], [m + 2*sigma_s ; flip(m - 2*sigma_s)], [0.96,0.98,1.00]);
    plot (xs, f (xs),'-.','color',[0.8,0.5,0.0],'linewidth',2);
    plot (xs,m,'-.','color',[0.4,0.6,0.8],'linewidth',2);
    plot (x, y, 'ok','markersize',8,'linewidth',2);
    for i = 1:N
      plot (xs,ys(i,:),'-.','color',[0.50+i/8/N,0.50+i/4/N,0.9-i/4/N],'linewidth',1);
    end
    grid on;
    xlabel ('x');
    ylabel ('y');
    ylim ([-3, 3]);
    legend (leg);
    legend ('location','southeast');
  end

end



% ---------------------------------------------------------------------
%
% function for the covarince matrix
%
%   Km (x1, x2, sig_eta2, l)
%
%   x1, x2:  Inputs to the covarince matrix
%   sig_eta2:    Scaling parameter of the squared exponential kernel
%   l:       Characteristic length-scale of the squared exponential kernel
%
% ---------------------------------------------------------------------

function Kx = Km (x1, x2, sig_eta2, l)
  n1 = 0;%?                 % number of inputs in x1
  n2 = 0;%?                 % number of inputs in x2
  Kx = 0;%?                 % initialize zero matrix of appropriate size
  for i = 0;%?              % loop over all inputs in x1
    for j = 0;%?            % loop over all inputs in x2
      Kx(i,j) = 0;%?                  % kernel function
    end
  end
end


% ---------------------------------------------------------------------
%
% function for the squared exponential kernel
%
%   k (x1, x2, sig_eta2, l)
%
%   x1, x2:  Inputs to the kernel
%   sig_eta2:    Scaling parameter
%   l:       Characteristic length-scale
%
% ---------------------------------------------------------------------

function kx = k (x1, x2, sig_eta2, l)
  kx = 0;%?
end