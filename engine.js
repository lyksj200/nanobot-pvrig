// SPDX-License-Identifier: Apache-2.0
// Run only the three built-in examples from the public CLI in a dedicated worker.
let runtime;
async function boot() {
  self.postMessage({progress:'正在加载浏览器版 Python'});
  const base = 'https://cdn.jsdelivr.net/pyodide/v0.27.7/full/';
  if (!self.loadPyodide) importScripts(base+'pyodide.js');
  const py = await self.loadPyodide({indexURL:base,fullStdLib:false});
  self.postMessage({progress:'正在加载 NumPy 和演示脚本'});
  await Promise.all([py.loadPackage('numpy'),...['design_cycle.py','pose_search.py'].map(async name=>{
    const res=await fetch(name);
    if(!res.ok) throw Error('缺少文件 '+name);
    py.FS.writeFile(name,await res.text());
  })]);
  py.runPython(`
import sys, io, contextlib
sys.path.insert(0, ".")
import design_cycle
def run_example(case):
    if case not in design_cycle.SCENARIOS:
        raise ValueError(case)
    stream = io.StringIO()
    with contextlib.redirect_stdout(stream):
        design_cycle.main(["--scenario", case])
    return stream.getvalue()
`);
  return py;
}
self.onmessage = async ({data:scenario})=>{
  if(!['shift','split','keep'].includes(scenario)) return;
  try {
    const py = await (runtime ||= boot());
    self.postMessage({progress:'正在计算两轮筛选结果'});
    py.globals.set('scenario',scenario);
    const log=py.runPython('run_example(scenario)');
    self.postMessage({scenario,log});
  } catch(e) {
    self.postMessage({error:String(e).slice(0,200)});
  }
};
