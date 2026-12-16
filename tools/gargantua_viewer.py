#!/usr/bin/env python3
"""Desktop controller for the strict OpenCL renderer. No Python ray tracing."""
import argparse
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from PIL import Image, ImageTk

ROOT = Path(__file__).resolve().parents[1]
DEFAULT = ROOT / 'scenes/gargantua_atmosphere.scene'
FIELDS = [('Spin', 'spin', 0, .998, .97), ('Temperature (K)', 'temp', 3000, 10000, 5800),
          ('Disk intensity', 'intensity', .2, 5, 2), ('Doppler contrast', 'doppler', 0, 1, .1),
          ('Optical depth', 'optical_depth', .1, 4, 1), ('Atmosphere', 'cinematic_atmosphere', 0, 1, .25),
          ('Grazing glow', 'cinematic_grazing', 0, 4, 2.5), ('Plasma streams', 'cinematic_streams', 0, 1, .85),
          ('Elevation (°)', 'elevation', -35, 35, 1.39), ('Azimuth (°)', 'azimuth', -180, 180, 0),
          ('Distance (M)', 'distance', 18, 75, 35), ('Field of view (°)', 'fov', 15, 65, 34),
          ('Exposure', 'exposure', .2, 3, 1.05), ('Glare', 'glare', 0, .1, .018), ('Plasma time (M)', 'time', 0, 300, 0)]


def scene_text(values):
    text = DEFAULT.read_text()
    for key in ('spin','temp','intensity','doppler','optical_depth','cinematic_atmosphere','cinematic_grazing','cinematic_streams','time'):
        text, count = re.subn(r'(?m)(?<=\s)'+key+r'\s+[-+\d.eE]+', f'{key} {values[key]:.9g}', text, count=1)
        if count != 1:
            raise ValueError(f'Missing scene field {key}')
    return text


def render_args(v, folder, resolution, spp, batch, device, fp32):
    w,h = map(int,resolution.split('x'))
    e,a = math.radians(v['elevation']), math.radians(v['azimuth'])
    d = v['distance']
    pos = (d*math.cos(e)*math.sin(a), d*math.sin(e), d*math.cos(e)*math.cos(a))
    return [str(ROOT/'build/wr_render'),str(folder/'scene.scene'),str(folder/'final.ppm'),
            '--backend','opencl','--device',str(device),*(['--gpu-fp32'] if fp32 else []),
            '--size',str(w),str(h),'--spp',str(spp),'--progressive',str(batch),str(folder/'preview.ppm'),
            '--view',*(f'{x:.10g}' for x in pos),'0','0','0',str(v['fov']),
            '--filmic','--exposure',str(v['exposure']),'--glare',str(v['glare']),'--hdr',str(folder/'final.pfm')]


class Viewer:
    def __init__(self, root, args):
        self.root=root; self.args=args; self.process=None; self.log=None; self.folder=None; self.pending=False
        self.tmp=tempfile.TemporaryDirectory(prefix='wave-tracer-'); self.serial=0; self.last_mtime=0
        self.image=None; self.photo=None; self.drag=None; self.stopping=False; self.started=0
        self.stop_at=0; self.progress=tk.IntVar(); self.status=tk.StringVar(value='Ready • OpenCL GPU only')
        self.vars={}; self.labels={}; self.spp=tk.IntVar(value=16); self.batch=tk.IntVar(value=1)
        self.res=tk.StringVar(value='480x270'); self.precision=tk.StringVar(value='FP32' if not args.fp64 else 'FP64')
        root.title('Wave Tracer | Gargantua Studio'); root.geometry('1200x840'); root.minsize(840,600)
        root.configure(bg='#101216'); style=ttk.Style(root); style.theme_use('clam')
        style.configure('.',background='#1b1f26',foreground='#e6e9ef',fieldbackground='#252a34',bordercolor='#343b47',lightcolor='#343b47',darkcolor='#343b47')
        style.configure('TButton',padding=6); style.configure('TLabel',padding=1); style.configure('Title.TLabel',font=('Sans',17,'bold'))
        style.configure('Horizontal.TProgressbar',background='#d5a35b',troughcolor='#252a34')
        style.map('TButton',background=[('active','#394251')]); style.map('TCombobox',fieldbackground=[('readonly','#252a34')],foreground=[('readonly','#e6e9ef')]);
        top=ttk.Frame(root,padding=10); top.pack(fill='x'); ttk.Label(top,text='GARGANTUA  /  STUDIO',style='Title.TLabel').pack(side='left')
        ttk.Label(top,text='KERR  •  OPENCL  •  PROGRESSIVE').pack(side='right')
        bottom=ttk.Frame(root,padding=10);bottom.pack(side='bottom',fill='x');self.bar=ttk.Progressbar(bottom,variable=self.progress,maximum=16);self.bar.pack(fill='x');ttk.Label(bottom,textvariable=self.status).pack(anchor='w')
        body=ttk.Frame(root); body.pack(fill='both',expand=True)
        side=ttk.Frame(body,padding=10,width=300); side.pack(side='right',fill='y')
        left=ttk.Frame(body,padding=(10,0,0,0)); left.pack(side='left',fill='both',expand=True)
        self.canvas=tk.Canvas(left,bg='#08090c',highlightthickness=0); self.canvas.pack(fill='both',expand=True)
        self.canvas.bind('<Configure>',lambda _:self.draw()); self.canvas.bind('<ButtonPress-1>',self.press); self.canvas.bind('<ButtonRelease-1>',self.release)
        self.canvas.bind('<Button-4>',lambda _:self.zoom(-2)); self.canvas.bind('<Button-5>',lambda _:self.zoom(2)); self.canvas.bind('<MouseWheel>',lambda e:self.zoom(-2 if e.delta>0 else 2))
        ttk.Label(left,text='Drag to orbit  •  Scroll to dolly  •  Apply to render adjusted parameters').pack(fill='x',pady=6)
        ttk.Label(side,text='SCENE / CAMERA').pack(anchor='w')
        pane=ttk.Frame(side);pane.pack(fill='both',expand=True)
        scroll=tk.Canvas(pane,width=286,height=350,bg='#1b1f26',highlightthickness=0); scrollbar=ttk.Scrollbar(pane,orient='vertical',command=scroll.yview)
        frame=ttk.Frame(scroll); scroll.create_window((0,0),window=frame,anchor='nw',width=270); frame.bind('<Configure>',lambda _:scroll.configure(scrollregion=scroll.bbox('all'))); scroll.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side='right',fill='y'); scroll.pack(fill='both',expand=True)
        for name,key,lo,hi,initial in FIELDS:
            row=ttk.Frame(frame); row.pack(fill='x',pady=(4,0)); ttk.Label(row,text=name).pack(side='left')
            v=tk.DoubleVar(value=initial); self.vars[key]=v; label=ttk.Label(row,text=f'{initial:.3g}',width=8,anchor='e');label.pack(side='right');self.labels[key]=label
            ttk.Scale(frame,from_=lo,to=hi,variable=v,command=lambda x,k=key:self.labels[k].configure(text=f'{float(x):.4g}')).pack(fill='x')
        controls=ttk.Frame(side);controls.pack(fill='x',pady=8)
        for i,(name,var,opts) in enumerate([('Resolution',self.res,['240x135','480x270','960x540','1280x720','1920x1080','3840x2160']),('Precision',self.precision,['FP32','FP64'])]):
            ttk.Label(controls,text=name).grid(row=i,column=0,sticky='w');ttk.Combobox(controls,textvariable=var,values=opts,state='readonly',width=14).grid(row=i,column=1,sticky='ew',pady=2)
        for i,(name,var,upper) in enumerate([('Target spp',self.spp,256),('Pass spp',self.batch,32)],2):
            ttk.Label(controls,text=name).grid(row=i,column=0,sticky='w');ttk.Spinbox(controls,from_=1,to=upper,textvariable=var,width=12).grid(row=i,column=1,pady=2)
        buttons=ttk.Frame(side);buttons.pack(fill='x');buttons.columnconfigure(0,weight=1);buttons.columnconfigure(1,weight=1)
        ttk.Button(buttons,text='Apply / Render',command=self.render).grid(row=0,column=0,sticky='ew');ttk.Button(buttons,text='Stop',command=self.stop).grid(row=0,column=1,sticky='ew')
        ttk.Button(buttons,text='Reset scene',command=self.reset).grid(row=1,column=0,sticky='ew');ttk.Button(buttons,text='Save image',command=self.save).grid(row=1,column=1,sticky='ew')
        ttk.Button(side,text='Save final HDR (PFM)',command=lambda:self.save(True)).pack(fill='x');ttk.Button(side,text='View render log',command=self.show_log).pack(fill='x')
        root.protocol('WM_DELETE_WINDOW',self.close);root.after(100,self.poll)
        reference=ROOT/'renders/gargantua_v4.png'
        if reference.exists():self.image=Image.open(reference).convert('RGB');self.draw();self.status.set('V4 reference • Apply / Render to start GPU')
        if args.auto:root.after(200,self.render)
    def values(self):return {k:v.get() for k,v in self.vars.items()}
    def reset(self):
        for _,k,_,_,v in FIELDS:self.vars[k].set(v);self.labels[k].configure(text=f'{v:.4g}')
        self.render()
    def press(self,e):self.drag=(e.x,e.y)
    def release(self,e):
        if not self.drag:return
        dx=e.x-self.drag[0];dy=e.y-self.drag[1];self.drag=None
        if abs(dx)+abs(dy)<4:return
        self.vars['azimuth'].set((self.vars['azimuth'].get()+dx*.25+180)%360-180)
        self.vars['elevation'].set(max(-35,min(35,self.vars['elevation'].get()+dy*.15)))
        for k in ('azimuth','elevation'):self.labels[k].configure(text=f'{self.vars[k].get():.4g}')
        self.render()
    def zoom(self,d):
        v=self.vars['distance'];v.set(max(18,min(75,v.get()+d)));self.labels['distance'].configure(text=f'{v.get():.4g}');self.render()
    def draw(self):
        if self.image is None:return
        im=self.image; scale=min(max(1,self.canvas.winfo_width())/im.width,max(1,self.canvas.winfo_height())/im.height);im=im.resize((max(1,int(im.width*scale)),max(1,int(im.height*scale))),Image.Resampling.LANCZOS)
        self.photo=ImageTk.PhotoImage(im);self.canvas.delete('all');self.canvas.create_image(self.canvas.winfo_width()//2,self.canvas.winfo_height()//2,image=self.photo)
    def render(self):
        if self.process is not None:
            self.pending=True;self.cancel();return
        try:
            spp,batch=self.spp.get(),self.batch.get()
            if not 1<=spp<=256 or not 1<=batch<=32:raise ValueError('spp must be 1–256; pass spp 1–32')
            if not (ROOT/'build/wr_render').is_file():raise ValueError('Build first: make -j$(nproc) build/wr_render')
            self.serial+=1;self.folder=Path(self.tmp.name)/str(self.serial);self.folder.mkdir()
            v=self.values();(self.folder/'scene.scene').write_text(scene_text(v));cmd=render_args(v,self.folder,self.res.get(),spp,batch,self.args.device,self.precision.get()=='FP32')
            self.log=open(self.folder/'render.log','wb');self.process=subprocess.Popen(cmd,cwd=ROOT,stdout=self.log,stderr=subprocess.STDOUT)
            self.last_mtime=0;self.progress.set(0);self.bar.configure(maximum=spp);self.started=time.monotonic();self.status.set('Compiling GPU kernel / rendering first pass…');self.stopping=False
        except (OSError,ValueError,tk.TclError) as e:
            if self.log:self.log.close();self.log=None
            self.status.set(str(e));messagebox.showerror('Render error',str(e))
    def cancel(self):
        if self.process and self.process.poll() is None and not self.stopping:
            self.process.terminate();self.stopping=True;self.stop_at=time.monotonic();self.status.set('Stopping current render…')
    def stop(self):self.pending=False;self.cancel()
    def poll(self):
        if self.process is not None:
            preview=self.folder/'preview.ppm'
            if preview.exists():
                stamp=preview.stat().st_mtime_ns
                if stamp!=self.last_mtime:
                    try:self.image=Image.open(preview).convert('RGB');self.last_mtime=stamp;self.draw()
                    except OSError:pass
            text=(self.folder/'render.log').read_text(errors='replace');matches=re.findall(r'^progress (\d+)$',text,re.M)
            if matches and not self.stopping:
                n=int(matches[-1]);self.progress.set(n);self.status.set(f'GPU • {n}/{int(float(self.bar["maximum"]))} spp • {time.monotonic()-self.started:.1f} s')
            rc=self.process.poll()
            if rc is None and self.stopping and time.monotonic()-self.stop_at>3:self.process.kill()
            if rc is not None:
                self.log.close();self.log=None;self.process=None
                if self.stopping:self.status.set('Stopped • last completed pass retained')
                elif rc==0:
                    self.image=Image.open(self.folder/'final.ppm').convert('RGB');self.draw();self.status.set(f'Complete • {time.monotonic()-self.started:.1f} s • GPU')
                else:self.status.set(f'Render failed ({rc}) • see render log');messagebox.showerror('GPU rendering failed',text[-3000:])
                self.stopping=False
                if self.pending:self.pending=False;self.render()
        self.root.after(150,self.poll)
    def save(self,hdr=False):
        if hdr:
            p=self.folder/'final.pfm' if self.folder else None
            if self.process or not p or not p.exists() or not (self.folder/'final.ppm').exists():messagebox.showinfo('HDR','Complete a render first.');return
            out=filedialog.asksaveasfilename(defaultextension='.pfm',filetypes=[('HDR PFM','*.pfm')]);
            if out:shutil.copyfile(p,out)
        elif self.image:
            out=filedialog.asksaveasfilename(defaultextension='.png',filetypes=[('PNG','*.png'),('PPM','*.ppm')]);
            if out:self.image.save(out)
    def show_log(self):
        win=tk.Toplevel(self.root);win.title('Renderer log');txt=tk.Text(win,width=90,height=25);txt.pack(fill='both',expand=True);txt.insert('1.0',(self.folder/'render.log').read_text(errors='replace') if self.folder else 'No render yet.');txt.configure(state='disabled')
    def close(self):
        if self.process:
            self.process.kill();self.process.wait()
        if self.log:self.log.close()
        self.tmp.cleanup();self.root.destroy()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--device',type=int,default=0);p.add_argument('--fp64',action='store_true');p.add_argument('--auto',action='store_true');args=p.parse_args()
    root=tk.Tk();Viewer(root,args);root.mainloop()

if __name__=='__main__':main()
