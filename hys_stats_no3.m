clear all
close all hidden

model='interaction';

dat=readtable('fert_data','VariableNamingRule','preserve');

pots=unique(dat.Pot);	% Pot names

np=length(pots);	% Number of pots

% Data wrangling
no3_dat=NaN(9,2,20);
xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0 25 50 75 100];
for i=1:5
	temp=dat.NO3(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"F")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	no3_dat(i,1,1:tl)=temp;
	temp=dat.NO3(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"B")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	no3_dat(i,2,1:tl)=temp;
end
for i=6:9
	temp=dat.NO3(matches(dat.Pot,pots(21:40))+matches(dat.Direction,"B")+(dat.CaNO3==xf(i))==3)';
	tl=length(temp);
	no3_dat(i,1,1:tl)=temp;
	temp=dat.NO3(matches(dat.Pot,pots(1:20))+matches(dat.Direction,"F")+(dat.CaNO3==xb(i))==3)';
	tl=length(temp);
	no3_dat(i,2,1:tl)=temp;
end

no3_sum=NaN(9,2,3);
for i=1:9
	no3_sum(i,1,1)=mean(no3_dat(i,1,:),"omitnan");
	temp=squeeze(no3_dat(i,1,~isnan(squeeze(no3_dat(i,1,:)))));
	no3_sum(i,1,2:3)=bootci(999,@mean,temp); 
	no3_sum(i,2,1)=mean(no3_dat(i,2,:),"omitnan");
	temp=squeeze(no3_dat(i,2,~isnan(squeeze(no3_dat(i,2,:)))));
	no3_sum(i,2,2)=std(no3_dat(i,2,:),"omitnan");
	no3_sum(i,2,2:3)=bootci(999,@mean,temp);
end

%fig1=figure('Position',[15 45 1600 450]);
fig1=figure();
ax1=gca;
ax1.FontSize=15;
%subplot('Position',[0.1 0.15 0.23 0.72])
cmap=lines(4);
xlim([0 100]);
ylim([0 200]);
arrow([xf(1:4)' squeeze(no3_sum(1:4,1,1))],[xf(2:5)' squeeze(no3_sum(2:5,1,1))],'Width',4);
arrow([xf(5:end-1)' squeeze(no3_sum(5:end-1,1,1))],[xf(6:end)' squeeze(no3_sum(6:end,1,1))],'Width',2);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(no3_sum(1:5,1,2))' fliplr(squeeze(no3_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(no3_sum(5:9,1,2))' fliplr(squeeze(no3_sum(5:9,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),20,0);
myTxtFmt(ylabel('NO_3^-'),20,0);
myTxtFmt(title('Starting forward','FontWeight','normal'),20,0);

fig2=figure();
%subplot('Position',[0.4 0.15 0.23 0.72])
ax2=gca;
ax2.FontSize=15;
xlim([0 100]);
ylim([0 200]);
arrow([xb(1:4)' squeeze(no3_sum(1:4,2,1))],[xb(2:5)' squeeze(no3_sum(2:5,2,1))],'Width',2);
arrow([xb(5:end-1)' squeeze(no3_sum(5:end-1,2,1))],[xb(6:end)' squeeze(no3_sum(6:end,2,1))],'Width',4);
hold 'on'
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(no3_sum(1:5,2,2))' fliplr(squeeze(no3_sum(1:5,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(no3_sum(5:9,2,2))' fliplr(squeeze(no3_sum(5:9,2,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'
box 'on'
myTxtFmt(xlabel('% inorganic fertilizer'),20,0);
myTxtFmt(ylabel('NO_3^-'),20,0);
myTxtFmt(title('Starting backward','FontWeight','normal'),20,0);

%subplot('Position',[0.7 0.15 0.23 0.72])
fig3=figure();
ax=gca;

% Three-way ANOVA on all nonperturbed data
% Data wrangling (linear indexing) specifically for ANOVA
n_dat=sum(sum(sum(isnan(no3_dat))))+sum(sum(isnan(squeeze(no3_dat(5,:,:)))));
lin_dat=NaN(1,n_dat);
g1=NaN(1,n_dat);	% Fertilization
g2=NaN(1,n_dat);	% Current direction
g3=NaN(1,n_dat);	% Starting direction

xf=[0:25:100 75 50 25 0];
xb=[100 75 50 25 0:25:100];

j=1;
for i1=1:2
	nfb=j-1;
	for i2=1:9
		for i3=1:20
			if ~isnan(no3_dat(i2,i1,i3))
				lin_dat(1,j)=no3_dat(i2,i1,i3);
				if i1==1
					g1(1,j)=xf(i2);
				else
					g1(1,j)=xb(i2);
				end
				if i2<6
					g2(1,j)=i1-1;
				else
					g2(1,j)=~(i1-1);
				end
				g3(1,j)=i1-1;
				j=j+1;
				if i2==5
					lin_dat(1,j)=lin_dat(1,j-1);
					g1(1,j)=g1(1,j-1);
					g2(1,j)=~g2(1,j-1);
					g3(1,j)=g3(1,j-1);
					j=j+1;
				end
			end
		end
	end
end

% Regression
lmtbl=table(g1',g2',g3',lin_dat','VariableNames',{'Fert.','St. dir.','Cur. dir.','y'});
lmmdl=fitlm(lmtbl,'interactions')

% Three-way ANOVA
[p1 tbl1]=anovan(lin_dat,{g1,g2,g3},'model',model,'varnames',{'Fert.','St. dir.','Cur. dir.'});

% Two-way ANOVA starting forward
lin_dat_f=lin_dat(1,1:nfb);
g1_f=g1(1,1:nfb);
g2_f=g2(1,1:nfb);

[p2 tbl2]=anovan(lin_dat_f,{g1_f,g2_f},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA starting backward
lin_dat_b=lin_dat(1,nfb+1:end);
g1_b=g1(1,nfb+1:end);
g2_b=g2(1,nfb+1:end);

[p3 tbl3]=anovan(lin_dat_b,{g1_b,g2_b},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going forward and starting backward going forward
ff_ind=find(g2_f==0);
lin_dat_ff=lin_dat_f(ff_ind);
g1_ff=g1_f(ff_ind);
g2_ff=g2_f(ff_ind);

bf_ind=find(g2_b==0);
lin_dat_bf=lin_dat_b(bf_ind);
g1_bf=g1_b(bf_ind);
g2_bf=g2_b(bf_ind);

[p4 tbl4]=anovan([lin_dat_ff lin_dat_bf],{[g1_ff g1_bf],[g2_ff ~g2_bf]},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going forward and starting backward going backward
bb_ind=find(g2_b==1);
lin_dat_bb=lin_dat_b(bb_ind);
g1_bb=g1_b(bb_ind);
g2_bb=g2_b(bb_ind);

[p5 tbl5]=anovan([lin_dat_ff lin_dat_bb],{[g1_ff g1_bb],[g2_ff g2_bb]},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going backward and backward starting going forward
fb_ind=find(g2_f==1);
lin_dat_fb=lin_dat_f(fb_ind);
g1_fb=g1_f(fb_ind);
g2_fb=g2_f(fb_ind);

[p6 tbl6]=anovan([lin_dat_fb lin_dat_bf],{[g1_fb g1_bf],[g2_fb g2_bf]},'model',model,'varnames',{'Fert.','Dir.'});

% Two-way ANOVA comparing starting forward going backward and starting backward going backward
[p7 tbl7]=anovan([lin_dat_fb lin_dat_bb],{[g1_fb g1_bb],[g2_fb ~g2_bb]},'model',model,'varnames',{'Fert.','Dir.'});

aovObj = findall(0,'Type','uicontrol','Tag','Heading');
aovObj(7).String='ANOVA (all)';
aovObj(6).String='ANOVA (starting forward - ff vs fb)';
aovObj(5).String='ANOVA (starting backward - bf vs bb)';
aovObj(4).String='ANOVA (ff vs bf)';
aovObj(3).String='ANOVA (ff vs bb)';
aovObj(2).String='ANOVA (fb vs bf)';
aovObj(1).String='ANOVA (fb vs bb)';

% ANOVA just for 25% fertilizer upper branch
anova1([squeeze(no3_dat(2,1,:)) squeeze(no3_dat([4 6],2,:))']);

% 75% fertilizer lower branch
anova1([squeeze(no3_dat(6,1,:)) squeeze(no3_dat(8,2,:))]);

% Summary figure
fig4=figure();
xlim([0 100]);
ylim([0 200]);
arrow([xf(1:end-1)' squeeze(no3_sum(1:end-1,1,1))],[xf(2:end)' squeeze(no3_sum(2:end,1,1))]);
hold 'on'
patch([xf(1:5) fliplr(xf(1:5))],[squeeze(no3_sum(1:5,1,2))' fliplr(squeeze(no3_sum(1:5,1,3))')],cmap(1,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xf(5:9) fliplr(xf(5:9))],[squeeze(no3_sum(5:9,1,2))' fliplr(squeeze(no3_sum(5:9,1,3))')],cmap(2,:),'FaceAlpha',0.3,'EdgeColor','none');

arrow([xb(1:end-1)' squeeze(no3_sum(1:end-1,2,1))],[xb(2:end)' squeeze(no3_sum(2:end,2,1))]);
patch([xb(1:5) fliplr(xb(1:5))],[squeeze(no3_sum(1:5,2,2))' fliplr(squeeze(no3_sum(1:5,2,3))')],cmap(3,:),'FaceAlpha',0.3,'EdgeColor','none');
patch([xb(5:9) fliplr(xb(5:9))],[squeeze(no3_sum(5:9,2,2))' fliplr(squeeze(no3_sum(5:9,2,3))')],cmap(4,:),'FaceAlpha',0.3,'EdgeColor','none');
hold 'off'

xlabel('Fertization');
ylabel('NO3');
title('Summary');

printPdf(fig4,'hys_sum_no3');

%Inferred path
no3_full_sum=NaN(5,2);

no3_full_sum(1,1)=mean([reshape(no3_dat([1 9],1,:),[],1); squeeze(no3_dat(5,2,:))],"omitnan");
no3_full_sum(2,1)=mean([squeeze(no3_dat(2,1,:)); squeeze(no3_dat(4,2,:))],"omitnan");
no3_full_sum(3,1)=mean([squeeze(no3_dat(3,1,:)); reshape(no3_dat([3 7],2,:),[],1)],"omitnan");
no3_full_sum(4,1)=mean([reshape(no3_dat([4 6],1,:),[],1); squeeze(no3_dat(2,2,:))],"omitnan");
no3_full_sum(5,1)=mean([squeeze(no3_dat(5,1,:)); squeeze(no3_dat(1,2,:))],"omitnan");

no3_full_sum([1 2],2)=no3_sum([9 8],2,1);
no3_full_sum([3 4],2)=no3_sum([7 8],1,1);
no3_full_sum(5,2)=no3_full_sum(1,1);

yf=fit(xf(1:5)',no3_full_sum(:,1),'poly3');
plot(ax,0:1:100,yf(0:1:100),'-k','LineWidth',3);
hold(ax,'on');
%plot(ax,xf(1:5),no3_full_sum(:,1),'.k','MarkerSize',20);

yb=fit(xb(1:5)',no3_full_sum(:,2),'poly3');
plot(ax,0:1:100,yb(0:1:100),'-k','LineWidth',3);
%plot(ax,xb(1:5),no3_full_sum(:,2),'.k','MarkerSize',20);

plot(ax,[0 25],[yf(0) 200],'-k','LineWidth',3);

yu1=fit([0 12.5 25]',[yf(0) 120 200]','poly2');
plot(ax,0:1:25,yu1(0:1:25),'--k','LineWidth',3);

yu2=fit([0 25 50]',[yf(0) no3_full_sum(2,1)'-10 yf(50)]','poly2');
plot(ax,0:1:50,yu2(0:1:50),'--k','LineWidth',3);

yu3=fit([50 75 100]',[yf(50) no3_full_sum(4,1)'-10 yb(100)]','poly2');
plot(ax,50:1:100,yu3(50:1:100),'--k','LineWidth',3);

hold(ax,'off');
box 'on';
ax.FontSize=15;
xlim(ax,[0 100]);
ylim(ax,[0 200]);
myTxtFmt(xlabel(ax,'% inorganic fertilizer'),20,0);
myTxtFmt(ylabel(ax,'NO_3^-'),20,0);
myTxtFmt(title(ax,'Inferred path','FontWeight','normal'),20,0);

ax1.Position=ax.Position;
ax2.Position=ax.Position;

print(fig1,'sf_no3','-dpng');
print(fig2,'sb_no3','-dpng');
print(fig3,'bif_no3','-dpng');

printPdf(fig1,'sf_no3');
printPdf(fig2,'sb_no3');
printPdf(fig3,'bif_no3');
