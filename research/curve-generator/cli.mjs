import {readFileSync} from 'node:fs';
import {generate,solve} from './engine.mjs';
const [cmd='generate',arg='0',mode='pell',genus='3']=process.argv.slice(2);
try {
  if(cmd==='generate'){
    const draw=generate(Number(arg),mode,Number(genus));
    console.log(JSON.stringify({...draw,result:solve(draw.model)},null,2));
  }else if(cmd==='solve'){
    const data=JSON.parse(readFileSync(arg,'utf8'));
    console.log(JSON.stringify(solve(data.model??data),null,2));
  }else throw Error('Use generate SEED [pell|blind] [GENUS] or solve FILE.json.');
}catch(e){console.error(e.message);process.exitCode=1;}
