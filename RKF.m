 % Runge-Kutta-Fehlberg method 
 % Approximate the solution to the initial-value problem
 % dy/dt=y-t^2+1 ; 0<=t<=2 ; y(0)=0.5; tolerance=10^(-5); hmin=0.01; hmax=0.25

 f = @(t,y) (y-t^2+1);
 a = input('Enter left end ponit, a:  ');
 b = input('Enter right end point, b:  ');
 n = input('Enter no. of subintervals, n: ');          
 alpha = input('Enter the initial condition, alpha:  ');
 tol = input('Enter tolerance, tol:  ');
 hmin = input('Enter minimum mesh, hmin:  ');
 hmax = input('Enter maximum mesh, hmax:  ');

 h = hmax;
 t = a;
 w = alpha;
 fprintf('  t         w\n');
 fprintf('%5.4f  %11.8f  \n', t, w);

 while t < b  
    k1 = h*f(t,w);
    k2 = h*f(t+h/4,w+k1/4);k3 = h*f(t+3*h/8,w+(3*k1+9*k2)/32);
    k4 = h*f(t+12*h/13,w+(1932*k1-7200*k2+7296*k3)/2197);
    k5 = h*f(t+h,w+439*k1/216-8*k2+3680*k3/513-845*k4/4104);
    k6 = h*f(t+h/2,w-8*k1/27+2*k2-3544*k3/2565+1859*k4/4104-11*k5/40);
    r = abs(k1/360-128*k3/4275-2197*k4/75240.0+k5/50+2*k6/55)/h;
    if r <= tol 
       t = t+h;
       w = w+25*k1/216+1408*k3/2565+2197*k4/4104-k5/5;
       fprintf('%5.4f  %11.8f  \n', t, w);
       plot(t,w,'b*'); grid on; 
       xlabel('t values'); ylabel('w values');
       hold on;
    end
    
    if r > 1.0e-20 
       delta = 0.84 * exp(0.25 * log(tol / r));
    else
       delta = 10.0;
    end
    
    if delta <= 0.1 
       h = 0.1*h;
    else
       if delta >= 4 
          h = 4.0 * h;
       else
          h = delta * h;
       end
    end
    
   
   if h > hmax 
      h = hmax;
   end
   if h < hmin 
     fprintf('Minimal h exceeded\n');
   else
      if t+h > b 
         if abs(b-t) < tol 
            t = b;
         else
            h = b-t;
         end
      end
   end
 end
