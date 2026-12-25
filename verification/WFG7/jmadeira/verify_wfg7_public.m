function verify_wfg7_public(root)
% Independent check of the FOUR continuous/mixed WFG7 prototype instances.
% Only public wrappers and reference CSVs are read. No private data/generator.
patterns = {'C','CD','CK','CDK'};
types_expected = {'CCCCCCCC','CDCDCDCD','CKCKCKCK','CKDCDKCK'};
folders = {'C_baseline','CD_baseline','CK_baseline','CDK_baseline'};
tol = 2e-12;
for ip=1:4
  inst = ['wfg7_' lower(patterns{ip}) '_8D'];
  folder = fullfile(root,'core',folders{ip});
  if ~isfile(fullfile(folder,[inst '.m'])), error('Missing wrapper: %s',inst); end
  addpath(folder);
  PB=feval(inst);
  if PB.nvar~=8 || PB.nobj~=3 || ~strcmp([PB.var_types{:}],types_expected{ip})
    error('%s: unexpected dimensions or pattern',inst);
  end
  path = fullfile(root,'reference_fronts',[inst '_front.csv']);
  if ~isfile(path), error('Missing reference: %s',path); end
  Fstored=dlmread(path,',');
  if ~isequal(size(Fstored),[29413,3]) || ~all(isfinite(Fstored(:)))
    error('%s: incomplete or invalid reference',inst);
  end
  zbase=PB.x0_idx(:)'; zstar=zbase; endpoint_idx=zeros(4,2);
  for i=1:8
    if strcmp(PB.var_types{i},'C')
      if i<=4
        for u=[0,.5,1]
          z=zbase; z(i)=PB.lb(i)+u*(PB.ub(i)-PB.lb(i)); y=PB.decode(z);
          if abs(y(i)/PB.ub(i)-u)>tol, error('Continuous position is not identity'); end
        end
      else
        lo=PB.lb(i); hi=PB.ub(i);
        for it=1:60
          mid=lo+(hi-lo)/2; z=zbase; z(i)=mid; y=PB.decode(z);
          if y(i)/PB.ub(i)<.35, lo=mid; else, hi=mid; end
        end
        zstar(i)=lo+(hi-lo)/2; z=zbase; z(i)=zstar(i); y=PB.decode(z);
        if abs(y(i)/PB.ub(i)-.35)>tol, error('Distance knot not reconstructed'); end
      end
    else
      ys=zeros(1,PB.m);
      for j=1:PB.m, z=zbase; z(i)=j; y=PB.decode(z); ys(j)=y(i)/PB.ub(i); end
      if any(diff(sort(ys))<=0), error('Repeated or non-bijective finite levels'); end
      if i<=4
        [d0,k0]=min(abs(ys)); [d1,k1]=min(abs(ys-1));
        if max(d0,d1)>tol, error('Position endpoints missing'); end
        endpoint_idx(i,:)=[k0,k1];
      else
        [err,k]=min(abs(ys-.35));
        if err>tol, error('Optimal distance knot missing'); end
        zstar(i)=k;
      end
    end
  end
  r=0; maxerr=0;
  for ia=0:171
    for ib=0:171
      if ia==0 && ib>0, continue; end
      a=ia/171; b=ib/171;
      y=realise_wfg7(a,b,[PB.var_types{:}]); z=zstar;
      for i=1:4
        if strcmp(PB.var_types{i},'C'), z(i)=y(i)*PB.ub(i); else, z(i)=endpoint_idx(i,1+(y(i)==1)); end
      end
      f=PB.func_idx(z); r=r+1;
      ref=[2*sin(pi*a/2)*sin(pi*b/2); 4*sin(pi*a/2)*cos(pi*b/2); 6*cos(pi*a/2)];
      err=max(abs(f(:)-ref)); maxerr=max(maxerr,err);
      if numel(f)~=3 || ~all(isfinite(f)) || err>tol, error('%s: reproduction failure at row %d',inst,r); end
      if max(abs(Fstored(r,:)'-ref))>tol, error('%s: full reference vector mismatch at row %d',inst,r); end
    end
  end
  if r~=29413, error('Incomplete traversal'); end
  fprintf('%s: %d points, full-vector reproduction PASS, max abs error %.17g\n', inst,r,maxerr);
end
fprintf('PASS: four continuous/mixed WFG7 prototypes. Finite D/K/DK are NOT checked here.\n');
end

function y=realise_wfg7(a,b,vt)
v=zeros(1,4);
for p=1:2
  i=2*p-1; j=i+1; q=[a,b]; q=q(p);
  if vt(i)=='C' && vt(j)=='C', v(i)=q; v(j)=q;
  elseif vt(i)=='C' || vt(j)=='C'
    if vt(i)=='C', c=i; f=j; else, c=j; f=i; end
    v(f)=double(q>.5); v(c)=2*q-v(f);
  else, error('At least one C per position pair is required');
  end
end
y=[zeros(1,4),.35*ones(1,4)];
for i=4:-1:1
  u=sum(y(i+1:8))/(8-i);
  if u<=.5, e=.02+1.96*u; else, e=98*u-48; end
  if v(i)==0 || v(i)==1, y(i)=v(i); else, y(i)=v(i)^(1/e); end
end
end
