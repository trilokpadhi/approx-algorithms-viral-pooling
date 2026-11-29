const C={ink:'#10233F',accent:'#087C83',soft:'#E9F4F4',muted:'#526375',line:'#B7C6D1',paper:'#FFFFFF'};
function text(slide,value,x,y,w,h,size=28,bold=false,color=C.ink){const s=slide.shapes.add({geometry:'textbox',position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});s.text=value;s.text.insets=0;s.text.style={typeface:'Arial',fontSize:size,bold,color};return s;}
function base(p,item,index){const s=p.slides.add({width:1280,height:720});s.background.fill=C.paper;text(s,item.title,72,48,1136,114,44,true);text(s,String(index+2).padStart(2,'0'),1160,665,50,28,20,false,C.muted);s.speakerNotes.text=item.note;return s;}
function line(s,x1,y1,x2,y2,color=C.line,width=2){s.shapes.add({geometry:'line',position:{left:Math.min(x1,x2),top:Math.min(y1,y2),width:Math.abs(x2-x1)||1,height:Math.abs(y2-y1)||1,verticalFlip:y2<y1},line:{fill:color,width}});}
function graph(s,x,y,gap,edges,chosen=[]){const xy=[[x,y],[x+gap,y],[x,y+gap],[x+gap,y+gap]];const nodes=xy.map(([cx,cy],i)=>s.shapes.add({geometry:'ellipse',position:{left:cx-29,top:cy-29,width:58,height:58},fill:chosen.includes(i)?C.accent:C.soft,line:{fill:C.line,width:1}}));for(const [a,b]of edges)s.shapes.connect(nodes[a],nodes[b],{kind:'straight',line:{fill:C.line,width:2}});xy.forEach(([cx,cy],i)=>text(s,'ABCD'[i],cx-17,cy-18,34,40,28,true,chosen.includes(i)?C.paper:C.ink));}
export function repairGraph({presentation}){const s=presentation.slides.getItem(2);for(const item of [...s.shapes.items])item.delete();text(s,'The chapter uses two graphs at the start',72,48,1136,114,44,true);text(s,'Compatibility graph G',80,180,500,44,30,true);text(s,'Unresolved-pair graph H',685,180,520,44,30,true);graph(s,175,300,190,[[0,1],[0,2],[1,2],[2,3]]);graph(s,795,300,190,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]);text(s,'Allowed mixing stays fixed',80,550,490,45,26);text(s,'Starts complete and loses separated edges',685,550,500,75,26);text(s,'Every vertex is a specimen. A feasible pool must be a clique in G.',80,640,1100,40,24,false,C.muted);}

function table(slide,headers,rows,footer){const count=rows.length+1;const h=Math.min(440,count*48);const t=slide.tables.add({rows:count,columns:headers.length,left:76,top:185,width:1128,height:h,values:[headers,...rows]});for(let i=0;i<count;i++)for(let j=0;j<headers.length;j++){const cell=t.getCell(i,j);cell.fill=i===0?C.ink:C.paper;cell.text.style={typeface:'Arial',fontSize:24,bold:i===0,color:i===0?C.paper:C.ink};}t.borders.assign({fill:'#D7E0E7',width:1,style:'solid'});if(footer)text(slide,footer,76,Math.max(630,185+h+24),1100,52,23,false,C.muted);}
export async function addBatch({presentation,input}){
 for(let index=input.start;index<input.end;index++){
  const item=input.slides[index],s=base(presentation,item,index);
  if(item.kind==='graphs'){
   text(s,'Compatibility graph G',80,180,500,44,30,true);text(s,'Unresolved-pair graph H',685,180,520,44,30,true);
   graph(s,175,300,190,[[0,1],[0,2],[1,2],[2,3]]);graph(s,795,300,190,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]);
   text(s,'Allowed mixing stays fixed',80,550,490,45,26);text(s,'Starts complete and loses separated edges',685,550,500,75,26);
   text(s,'Every vertex is a specimen. A feasible pool must be a clique in G.',80,640,1100,40,24,false,C.muted);
  }else if(item.kind==='greedy'){
   text(s,'Initially: 6 unresolved pairs',78,180,345,60,27,true);text(s,'Choose {A,B}: 2 pairs remain',455,180,345,60,27,true);text(s,'Choose {A,C}: 0 pairs remain',833,180,355,60,27,true);
   graph(s,135,305,150,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]);graph(s,510,305,150,[[0,1],[2,3]],[0,1]);graph(s,885,305,150,[],[0,2]);
   text(s,'Add {D} for coverage. Final signatures: A 110, B 100, C 010, D 001.',78,565,1100,75,28);
   text(s,'Illustrative complete G, capacity T=2. Each step removes separated edges from H.',78,650,1100,40,23,false,C.muted);
  }else if(item.kind==='pipeline'){
   const xs=[90,480,870],labels=['PD','GI','kGEM'],sub=['Refines the queue','Finds shared populations','Clusters sequences'];
   xs.forEach((x,i)=>{text(s,labels[i],x,230,280,70,48,true,C.accent);text(s,sub[i],x,315,280,100,28);if(i<2)line(s,x+285,270,x+355,270,C.ink,3);});
   text(s,'For two pools: request k = W × number of specimens in their union.',90,470,1100,80,30);
   text(s,'A shared cluster must contain observations from both pools.',90,575,1100,70,28);
  }else if(item.kind==='table')table(s,item.headers,item.rows,item.footer);
  else{
   const n=item.body.length,step=n===3?125:108;item.body.forEach((value,i)=>{text(s,String(i+1).padStart(2,'0'),80,190+i*step,52,44,26,true,C.accent);text(s,value,160,185+i*step,1010,step-18,29);});
   if(item.footer)text(s,item.footer,80,640,1100,50,23,false,C.muted);
  }
 }
 return {slideCount:presentation.slides.items.length};
}
export function repairGreedy({presentation}){const s=presentation.slides.getItem(4);for(const item of [...s.shapes.items])item.delete();text(s,'GPDA greedily separates unresolved pairs',72,48,1136,114,44,true);text(s,'Initially: 6 unresolved pairs',78,180,345,60,27,true);text(s,'Choose {A,B}: 2 pairs remain',455,180,345,60,27,true);text(s,'Choose {A,C}: 0 pairs remain',833,180,355,60,27,true);graph(s,135,305,150,[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]]);graph(s,510,305,150,[[0,1],[2,3]],[0,1]);graph(s,885,305,150,[],[0,2]);text(s,'Add {D} for coverage. Final signatures: A 110, B 100, C 010, D 001.',78,565,1100,75,28);text(s,'Illustrative complete G, capacity T=2. Each step removes separated edges from H.',78,650,1100,40,23,false,C.muted);}
