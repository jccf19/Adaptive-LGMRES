%modificado por jccf octurbre 2018

function [xsol, lastcycle, time, logres]=LGMRES_E_v2(A,b,mLE, lLE, dLE,itermax, tolerance)
tic;         %Time Control
tol=tolerance;
opts.tol=  tol;
%opts.tol= 1e-9;
% opts.disp= 0;
%maxit=1000;
maxit=itermax;
%load add20.mat;
%A=Problem.A;
%b=Problem.b;
%Name_Matrix='Problem'; color='r';
%b=ones(size(A,1),1);
x0=zeros(size(A,1),1);
m=mLE;
d=dLE;
lL=lLE;
l=lL;

s = m + d +l;
ST=s;
n=size (A,1);
flag=0;

restart=1;
r=b-A*x0;
res(1,:)=norm(r);
%beta2=res(1,:);
beta= res(1,1);
logres(1,:)= 1; %because norm(r)/norm(ro)=1
%iter(1,:)=restart;
miteracion(1,1)=m;
z=[];
%Preallocating for speed
w=zeros(n,m);
h=zeros(m+1,m);
%z=zeros(n,1);
ii=1; %Para matriz z


%%%%%%%%%%%First run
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
        H0=h;
        %hs=h;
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
        xm=x0+Z;
        x0=xm;
        logres(size(logres,1)+1,:)=abs(g(m+1,1)/res(1,1));
%Calculo de z(k) para iteración 1  (errors approximations)
        z(:,1)= Z;
%%%%%% Calculo de vectores armonicos de Ritz
H0(m+1,:)=[];
Fold=H0';
opts.v0=ones(size(Fold,1),1);
gf=R'*R;
E=zeros(m,d);
D=zeros(d,1);
%Compute the harmonic Ritz vectors
        %[E,D2]=eigs(df,d,'SM', opts);
        [E2,D2]=eigs(Fold,gf,d,'LM',opts);
        for pq=1:d
            D(pq,1)=abs(D2(pq,pq));
        end
        [~,I]=sort(D,1);
        for qq=1:d
            E(:,qq)=E2(:,I(qq,1));
        end
        dy0= V*E;
        dy=zeros(n,1);
    %%%% if dy0 is complex%%%%%%%%%%%%%%%%%%%%%%
            if isreal(dy0)==0
                ij=1; jj=0;
                while size(dy,2)<=d && ij <=d
                    if isreal(dy0(:,ij))==0 && norm(real(dy0(:,ij)))>0
                        dy(:,jj+1)= real(dy0(:,ij)); jj=size(dy,2);
                        if ij <=d
                            dy(:,jj+1)= abs(imag(dy0(:,ij)))*sqrt(1); jj=size(dy,2);
                            if ij <d
                                if dy0(:,ij)== conj(dy0(:,ij+1))
                                    ij=ij+2;
                                else
                                    ij=ij+1;
                                end
                            end
                        end
                    else
                        dy(:,jj+1)= dy0(:,ij);
                        ij=ij+1;
                        jj=size(dy,2);
                    end
                end
            else
                dy=dy0;
            end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Ev0=[]; %para comando opts.v0
while flag==0
%    v=[];
    r=b-A*x0;
    beta=norm(r);
    v(:,1)=r/beta;
    h=zeros(m+1,m);
    %s1=s;
    if size(z,2)<lL
        if ii<=lL
            l=ii;
            ii=ii+1;
        end
%         P=[];
%         h=[];
            s=m+d+l;
            for j=1:s                       %modified gram schmidt--Arnoldi
%                 if j<=m
%                     w(:,j)=A*v(:,j);
%                 else
%                     w(:,j)=A*dy(:,j-m);
%                 end
                if j<=m
                    w(:,j)=A*v(:,j);
                end
                if j>=m+1 &&  j<=m+d
                    w(:,j)=A*dy(:,j-m);
                end
                if j>=m+ d + 1 %&& j<=s -1
                     w(:,j)=A*z(:,l-(j-m-d-1));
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
       %     H0=h;
       %     hs=h;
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
            minimizer=R\G;


            for k=m+1:m+d       %se incluye vectores armónicos de Ritz
                V(:,k)=dy(:,k-m);
            end
            aux=V*minimizer;
            xm=x0+aux;
  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
         Z=z;
%         if l==1
%             z=aux;
%         else
%             for j=2:size(logres,1)-1
%                 z(:,j-1)=Z(:,j);
%             end
%             z(:,l)=aux;
%         end
        if size(z,2)<lL
            z(:,size(z,2)+1)=aux;
        else
            for j=2:lL
                z(:,j-1)=Z(:,j);
            end
                z(:,lL)=aux;
        end

            miteracion(size(miteracion,1)+1,1)=m;
            logres(size(logres,1)+1,:)=abs(g(s+1,1)/res(1,1));
            if (abs (g(s+1,1)))/res(1,1) <tol  || size(logres,1)==maxit   %empleando �ltima componente de g como residuo
            %if (res(size(res,1)))/res(1,1) <tol      %empleando �ltima componente de g como residuo
                flag=1;
            else
                x0=xm;                        %update and restart
                restart=restart+1;
            end
    %%%%%%%%%%%%%%%%%%%%Compute the harmonic Ritz vectors
    W=V(1:n,1:s);
    Fold=W'*A'*W;
    gf=R'*R;
    opts.v0=ones(size(Fold,1),1);
%     if size(Ev0)~=0
%         if s >= size(Ev0,1)
%             Ev1=zeros(s,1);
%             Ev1(1:size(Ev0,1),:)=Ev0;
%         end
%         if s < size(Ev0,1)
%             Ev0((s+1):size(Ev0,1),:)=[];
%             Ev1=Ev0;
%         end
%         Ev0=real(Ev1);
%         opts.v0= Ev0; %modif. octubre
%         Ev1=[];
%     end
    E=zeros(s,d);
    D=zeros(d,1);
%%%Compute the harmonic Ritz vectors
        %[E,D2]=eigs(df,d,'SM', opts);
        [E2,D2]=eigs(Fold,gf,d,'LM',opts);
        for pq=1:d
            D(pq,1)=abs(D2(pq,pq));
        end
        [~,I]=sort(D,1);
        for qq=1:d
            E(:,qq)=E2(:,I(qq,1));
        end
        dy0= V*E;
   dy=zeros(n,1);
        %%%% if dy0 is complex%%%%%%%%%%%%%%%%%%%%%%
            if isreal(dy0)==0
                ij=1; jj=0;
                while size(dy,2)<=d && ij <=d
                    if isreal(dy0(:,ij))==0 && norm(real(dy0(:,ij)))>0
                        dy(:,jj+1)= real(dy0(:,ij)); jj=size(dy,2);
                        if ij <=d
                            dy(:,jj+1)= abs(imag(dy0(:,ij)))*sqrt(1); jj=size(dy,2);
                            if ij <d
                                if dy0(:,ij)== conj(dy0(:,ij+1))
                                    ij=ij+2;
                                else
                                    ij=ij+1;
                                end
                            end
                        end
                    else
                        dy(:,jj+1)= dy0(:,ij);
                        ij=ij+1;
                        jj=size(dy,2);
                    end
                end
            else
                dy=dy0;
            end

    else % if size(logres,1)<=l;
        s=ST;
        l=lL;
        for j=1:s                       %modified gram schmidt--Arnoldi
            if j<=m
                w(:,j)=A*v(:,j);
            end
            if j>=m+1 &&  j<=m+d
                w(:,j)=A*dy(:,j-m);
            end
            if j>=m+ d + 1 %&& j<=s -1
                 w(:,j)=A*z(:,l-(j-m-d-1));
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
%         H0=h;
%         hs=h;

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
        for k=m+1:m+d
            V(:,k)=dy(:,k-m);
        end
        for k=m+d+1:s
            V(:,k)=z(:,l-(k-m-d-1));
        end
        minimizer=R\G;
        aux=V*minimizer;
        xm=x0+ aux;

        Z=z;
%         if l==1
%             z=aux;
%         else
%             for j=2:l
%                 z(:,j-1)=Z(:,j);
%             end
%             z(:,l)=aux;
%
%         end
        if size(z,2)<lL
            z(:,size(z,2)+1)=aux;
        else
            for j=2:lL
                z(:,j-1)=Z(:,j);
            end
                z(:,lL)=aux;
        end



        %res(restart+1,:)=(g(m+1,1));
        %iter(restart+1,:)=restart+1;
             %iter(restart+1,:)=restart+1;
            miteracion(size(miteracion,1)+1,1)=m;
            logres(size(logres,1)+1,:)=abs(g(s+1,1)/res(1,1));

            if (abs (g(s+1,1)))/res(1,1) <tol  || size(logres,1)==maxit   %empleando �ltima componente de g como residuo
            %if (res(size(res,1)))/res(1,1) <tol      %empleando �ltima componente de g como residuo
                flag=1;
   %             residuo= (abs (g(s+1,1)))/res(1,1);
            else
                x0=xm;                        %update and restart
                restart=restart+1;
            end
        %%%%%%%%%%%%%%%%%%%%Compute the harmonic Ritz vectors
        W=V(1:n,1:s);
        Fold=W'*A'*W;
        gf=R'*R;
        opts.v0=ones(size(Fold,1),1);
        %gf=hs'*hs;
        %gf=W'*A'*A*W;
        %df=Fold\gf;
        %if size(logres,1)>3
        %    opts.v0=abs(E2(:,3));
        %else
        %    opts.v0= rand(s,1);
        %end
        E=zeros(s,d);
        D=zeros(d,1);
        %[E,D2]=eigs(df,d,'SM', opts);
        [E2,D2]=eigs(Fold,gf,d,'LM',opts);
        for pq=1:d
            D(pq,1)=abs(D2(pq,pq));
        end
        [~,I]=sort(D,1);
        for qq=1:d
            E(:,qq)=E2(:,I(qq,1));
        end
        dy0= V*E;
        dy=zeros(n,1);
        %%%% if dy0 is complex%%%%%%%%%%%%%%%%%%%%%%
            if isreal(dy0)==0
                ij=1; jj=0;
                while size(dy,2)<=d && ij <=d
                    if isreal(dy0(:,ij))==0 && norm(real(dy0(:,ij)))>0
                        dy(:,jj+1)= real(dy0(:,ij)); jj=size(dy,2);
                        if ij <=d
                            dy(:,jj+1)= abs(imag(dy0(:,ij)))*sqrt(1); jj=size(dy,2);
                            if ij <d
                                if dy0(:,ij)== conj(dy0(:,ij+1))
                                    ij=ij+2;
                                else
                                    ij=ij+1;
                                end
                            end
                        end
                    else
                        dy(:,jj+1)= dy0(:,ij);
                        ij=ij+1;
                        jj=size(dy,2);
                    end
                end
            else
                dy=dy0;
            end


    end %if restarted
end  %while flag
xsol=xm;
tiempo=toc;     %Imprime tiempo de ejecuci�n
%subplot(1,1,1);
lastcycle=size(logres,1);
time=tiempo;
%semilogy(logres,color)
%legend(['LGMRES-E(27,2,1); cycle= ', num2str(lastcycle),'; t= ', num2str(tiempo),' s.'],'Location','SouthOutside');

% title(Name_Matrix);
% title(color);
% xlabel('Number of Restart Cycle');ylabel('|rj|/|r0|');
% legend(['PD-GMRES(27,alpha_{P}=', num2str(alpha0),',alpha_{D}=', num2str(delta0),'), t= ', num2str(tiempo)],'Location','Best');
%title(['Example 2.2 - Complementary cycles of GMRES. Nl=', num2str(Nl),'; delta=', num2str(dl)])
 %hold on
%  subplot(2,1,2);
%  plot(miteracion,color)
%  xlabel('Number of restart cycles');ylabel('m, restart parameters');
%   hold on




