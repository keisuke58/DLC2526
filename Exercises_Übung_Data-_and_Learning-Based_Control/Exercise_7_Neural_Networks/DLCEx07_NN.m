% ---------------------------------------------------------------------
%
% DLC exercise on learning functions with neural networks
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx07_NN (N)
%
%    N:      Number of training points
%            Default N = 50
%
% ---------------------------------------------------------------------
%
% (c) 2026 Mingzhou Yin, Institut für Regelungstechnik
%                        Leibniz Univerität Hannover
%
% ---------------------------------------------------------------------

function DLCEx07_NN (varargin)

  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  f = 0;%?                                  % anonymous function to be learned

  % Default values
  N = 0;%?                        % number of training points

  % Arguments from the user
  if nargin > 0
    N = varargin{1};              % argument: N
    if nargin > 1
      warning ('only 1 argument expected, ignoring the rest');
    end
  end

  n = 0;%?                        % number of inputs
  M = 0;%?                        % number of nodes
  eta = 0;%?                      % learning rate
  sigma_w = 0;%?                  % standard deviation of measurement error


  % -------------------------------------------------------------------
  % Neural network training
  % -------------------------------------------------------------------

  rng(1,'twister');               % set the random number generator

  f_nn = 0;%?                     % anonymous function of the network
  W = 0;%?                        % initialize random weight

  x = 0;%?                        % random training inputs
  o = 0;%?                        % initialize training outputs
  for i = 1:N
    o(i) = 0;%?                           % assign noisy training outputs
  end

  y = 0;%?                        % initialize network outputs
  W_diff = 1;
  while (W_diff > 1e-4)           % loop until W_new only differs marginally from W
    for i = 1:N
      y(i) = 0;%?                 % assign network outputs
    end
    e = 0;%?                      % compute the error e = o - y
    
    % Calculate the gradient term: \sum_k e_k * (d y_k / d W_i)
    temp = zeros(n,M);
    for i = 1:N
      temp = temp + 0;%?
    end

    W_new = 0;%?                  % compute new W
    W_diff = 0;%?                 % get norm of the diff. to previous W
    W = 0;%?                      % store new W
  end


  % -------------------------------------------------------------------
  % Test trained network
  % -------------------------------------------------------------------

  x1 = 0;%?                       % test data range of x1
  x2 = 0;%?                       % test data range of x2
  n_test = 0;%?                   % number of test data per dimension

  [X1,X2] = meshgrid(x1,x2);      % grid of test data points
  O = zeros(n_test,n_test);       % initialize true test outputs
  Y = zeros(n_test,n_test);       % initialize network test outputs
  for i = 1:n_test
    for j = 1:n_test
      O(i,j) = 0;%?                        % assign true test outputs
      Y(i,j) = 0;%?                        % assign network test outputs
    end
  end
  
  % Plots
  figure
  surf(X1,X2,O)
  axis tight
  xlabel('x1')
  ylabel('x2')
  zlabel('f(x1,x2)')
  view(3)
  title('Surface plot of the true function')

  figure
  surf(X1,X2,Y)
  axis tight
  xlabel('x1')
  ylabel('x2')
  zlabel('f(x1,x2)')
  view(3)
  title('Surface plot of the trained network')

end



% ----------------------------------------------------------------------
% Rectified linear unit
% ----------------------------------------------------------------------

function y = relu(x)
  y = max(0, x);
end

% ----------------------------------------------------------------------
% Gradient of rectified linear unit
% ----------------------------------------------------------------------

function y = relu_gradient(x)
  y = x > 0;
end