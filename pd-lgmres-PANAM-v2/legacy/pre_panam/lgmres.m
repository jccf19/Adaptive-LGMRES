function [xsol, lastcycle, time, logres] = lgmres(A,b,mL,lL,itermax, tolerance)
tic;         %Time Control
tol=tolerance;
maxit=itermax;
x0=zeros(size(A,1),1);
m=mL;
d=lL;
n=size (A,2);
flag=0;
r=b-A*x0;
res(1,:)=norm(r);
logres(1,:)= norm(r)/res(1,1);
miteracion(1,1)=m;

% %Preallocating for speed
w=zeros(n,m+d);
z=zeros(n,1);
ij=1; %Para matriz z

while flag==0
    beta=norm(r);
    v(:,1)=r/beta;
    h=zeros(m+1,m);
    if size(logres,1)==1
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
        Z=V*minimizer;
        xm=x0 + Z;
        r=b-A*xm;
        miteracion(size(miteracion,1)+1,1)=m; % Fijo para esta versión
        logres(size(logres,1)+1,:)=norm(r)/res(1,1);

        if logres(size(logres,1)) <tol
            flag=1;
        else
            x0=xm;                        %update and restart
        end

        %Calculo de z(k)
        z(:,ij)= Z;
    else
        if ij<=lL
            d=ij;
            ij=ij+1;
        end
        s=m+d;
        for j=1:s                       %modified gram schmidt--Arnoldi
                if j<=m
                    w(:,j)=A*v(:,j);
                else
                    w(:,j)=A*z(:,d-(j-m-1));
                end
            for i=1:j
                h(i,j)=w(:,j)'*v(:,i);
                w(:,j)=w(:,j)-h(i,j)*v(:,i);
            end
            h(j+1,j)=norm(w(:,j));
            if h(j+1,j)==0
                s=j;
                h2=zeros(s+1,s);
                for k=1:s
                    h2(:,k)=h(:,k);
                end
                h=h2;
            else
            v(:,j+1)=w(:,j)/h(j+1,j);
            end
        end
        g=zeros(s+1,1);
        g(1,1)=beta;
        for j=1:s                       %plane rotations (QR decompostion)
            P=eye(s+1);
            sin=h(j+1,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
            cos=h(j,j)/(sqrt(h(j+1,j)^2 + h(j,j)^2));
            P(j,j)=cos;
            P(j+1,j+1)=cos;
            P(j,j+1)=sin;
            P(j+1,j)=-sin;
            h=P*h;
            g=P*g;
        end
        R=zeros(s,s);
        G=zeros(s,1);
        V=zeros(n,s);
        for k=1:s
            G(k)=g(k);
            V(:,k)=v(:,k);
            for i=1:s
                R(k,i)=h(k,i);
            end
        end
        for k=m+1:s
            V(:,k)=z(:,d-(k-m-1));
        end
        minimizer=R\G;
        xm=x0+V*minimizer;
        r=b-A*xm;
        miteracion(size(miteracion,1)+1,1)=m;
        logres(size(logres,1)+1,:)=norm(r)/res(1,1);
        aux=V*minimizer;
        Z=z;
        if size(z,2)<lL
            z(:,size(z,2)+1)=aux;
        else
            for j=2:lL
                z(:,j-1)=Z(:,j);
            end
                z(:,lL)=aux;
        end


         if logres(size(logres,1),1) <tol || size(logres,1)==maxit
            flag=1;
         else
            x0=xm;                        %update and restart
         end


    end %if restarted

end  %while flag
xsol=xm;
tiempo=toc;     %Imprime tiempo de ejecucion
lastcycle=size(logres,1);
time= [tiempo];




