% ---------------------------------------------------------------------
%
% DLC exercise on learning functions with neural networks
%
% ---------------------------------------------------------------------
%
% Main function
%
%   DLCEx07_NN_sol (N)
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

function DLCEx07_NN_Sol (varargin)

  % -------------------------------------------------------------------
  % Parameters
  % -------------------------------------------------------------------

  f = @(x) max([x(1) x(2) x(1)+x(2) 0]);    % anonymous function to be learned

  % Default values
  N = 50;                         % number of training points

  % Arguments from the user
  if nargin > 0
    N = varargin{1};              % argument: N
    if nargin > 1
      warning ('only 1 argument expected, ignoring the rest');
    end
  end

  n = 2;                          % number of inputs
  M = 10;                         % number of nodes
  eta = 0.1;                      % learning rate
  sigma_w = 0.1;                  % standard deviation of measurement error


  % -------------------------------------------------------------------
  % Neural network training
  % -------------------------------------------------------------------

  rng(1,'twister');               % set the random number generator

  f_nn = @(x,W) sum(relu(W'*x));  % anonymous function of the network
  W = randn(n,M);                 % initialize random weight

  x = randn(n,N);                 % random training inputs
  o = zeros(N,1);                 % initialize training outputs
  for i = 1:N
    o(i) = f(x(:,i)) + sigma_w*randn;     % assign noisy training outputs
  end

  y = zeros(N,1);                 % initialize network outputs
  W_diff = 1;
  while (W_diff > 1e-4)           % loop until W_new only differs marginally from W
    for i = 1:N
      y(i) = f_nn(x(:,i),W);      % assign network outputs
    end
    e = o - y;                    % compute the error e = o - y
    
    % Calculate the gradient term: \sum_k e_k * (d y_k / d W_i)
    temp = zeros(n,M);
    for i = 1:N
      temp = temp + e(i)*x(:,i)*relu_gradient(x(:,i)'*W);
    end

    W_new = W + eta/N*temp;       % compute new W
    W_diff = norm(W_new - W);     % get norm of the diff. to previous W
    W = W_new;                    % store new W
  end


  % -------------------------------------------------------------------
  % Test trained network
  % -------------------------------------------------------------------

  x1 = -1:0.1:1;                  % test data range of x1
  x2 = -1:0.1:1;                  % test data range of x2
  n_test = length(x1);            % number of test data per dimension

  [X1,X2] = meshgrid(x1,x2);      % grid of test data points
  O = zeros(n_test,n_test);       % initialize true test outputs
  Y = zeros(n_test,n_test);       % initialize network test outputs
  for i = 1:n_test
    for j = 1:n_test
      O(i,j) = f([X1(i,j);X2(i,j)]);       % assign true test outputs
      Y(i,j) = f_nn([X1(i,j);X2(i,j)],W);  % assign network test outputs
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