%modificado por jccf octubre 2018
%This is a basic GMRES program with restart
%Inputs include A,x0,b,m,tol
%clear all
function [xsol, lastcycle, time, logres]=gmres_m(A,b,m,itermax, tolerance)
tic;         %Time Control
%load add20.mat;
tol=tolerance;
%convergencia=0;
%A=Problem.A;
%b=Problem.b;
%b=ones(size(A,1),1);
x0=zeros(size(A,1),1);
%m=30;
maxit=itermax;
%maxit=1000;
%color='r'; Name_Matrix='Cavity05';
[s,n]=size (A);
flag=0;
if (s~=n)
    error ('Matrix not square');
end
[i,j]=size (b);
if (s~=i)
    error ('Vector does not match size of matrix A');
end
if (j~=1)
    error ('Vector is not a column vector')
end
if (size (b)~=size(x0))
    error('Initial guess not right size');
end
%Preallocating for speed
h=zeros(m+1,m);
w=zeros(n,m);

restart=1;
r0=b-A*x0;
res(1,:)=norm(r0);
logres(1,:)=norm(r0)/res(1,1);
%logres(1,:)=norm(r0);


iter(1,:)=restart;
miteracion(iter(size(iter,1),:),1)=m;

while flag==0
    r=b-A*x0;
    beta=norm(r);
    v(:,1)=r/beta;
    for j=1:m                       %modified gram schmidt--Arnoldi
        w(:,j)=A*v(:,j);
        for i=1:j
            h(i,j)=w(:,j)'*v(:,i);
            w(:,j)=w(:,j)-h(i,j)*v(:,i);
        end
        h(j+1,j)=norm(w(:,j));
        if h(j+1,j)==0
            m=j;
            h2=zeros(m+1,m);
            for k=1:m
                h2(:,k)=h(:,k);
            end
            h=h2;
        else
        v(:,j+1)=w(:,j)/h(j+1,j);
        end
    end

    g=zeros(m+1,1);
    g(1,1)=beta;
    for j=1:m                       %plane rotations (QR decompostion)
        P=eye(m+1);
        sin=h(j+1,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
        cos=h(j,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
        P(j,j)=cos;
        P(j+1,j+1)=cos;
        P(j,j+1)=sin;
        P(j+1,j)=-sin;
        h=P*h;
        g=P*g;
    end
    R=zeros(m,m);
    G=zeros(m,1);
    V=zeros(n,m);
    for k=1:m
        G(k)=g(k);
        V(:,k)=v(:,k);
        for i=1:m
            R(k,i)=h(k,i);
        end
    end
    minimizer=R\G;
    xm=x0+V*minimizer;
    res(restart+1,:)=abs(g(m+1,1));
    iter(restart+1,:)=restart+1;
    miteracion(iter(size(iter,1),:),1)=m;
    %logres(restart+1,:)=abs(g(m+1,1)/res(1,1));
    %logres(restart+1,:)=abs(g(m+1,1));
    logres(size(logres,1)+1,:)=abs(g(m+1,1)/res(1,1));
    %logres(size(logres,1)+1,:)=abs(g(m+1,1));


    if (abs (g(m+1,1)))/res(1,1) <tol  || size(logres,1)==maxit    %empleando última componente de g como residuo
         flag=1;
         %residuo= (abs (g(m+1,1)))/res(1,1);
    else
        x0=xm;                        %update and restart
        restart=restart+1;
    end


end
xsol=xm;
%final=toc;
tiempo=toc;   %Imprime tiempo de ejecución
%subplot(1,1,1);
lastcycle=size(logres,1);
time= [tiempo];
  %semilogy(logres,color)
  %legend(['GMRES(30); cycle= ', num2str(lastcycle),'; t= ', num2str(tiempo),' s.'],'Location','SouthOutside');
%  title(Name_Matrix);
%  title(color);
%  xlabel('Number of Restart Cycle');ylabel('|rj|/|r0|');
% % % legend(['PD-GMRES(27,alpha_{P}=', num2str(alpha0),',alpha_{D}=', num2str(delta0),'), t= ', num2str(tiempo)],'Location','Best');
% % %title(['Example 2.2 - Complementary cycles of GMRES. Nl=', num2str(Nl),'; delta=', num2str(dl)])
%  hold on
%  subplot(2,1,2);
%  plot(miteracion,color)
%  xlabel('Number of Restart Cycle');ylabel('m, restart parameters');
%  hold on
% % tiempoC= [size(logres,1) sum(miteracion) tiempo];
