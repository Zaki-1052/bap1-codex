// discussion/astra-lab-meeting/build/finish.mjs
import path from 'node:path'
import {pathToFileURL} from 'node:url'
import fs from 'node:fs'
const [v,S,pythonExecutable]=process.argv.slice(2),workspaceDir=path.resolve(import.meta.dirname,'..'),stage=path.join(import.meta.dirname,v)
const {finalizePresentation}=await import(pathToFileURL(S+'/container_tools/artifact_tool_utils.mjs').href)
const requiredNativeTableOwnerSlides=JSON.parse(fs.readFileSync(stage+'/inventory.json')).flatMap((d,i)=>d.data?[i+1]:[])
await finalizePresentation({workspaceDir,pythonExecutable,candidatePath:stage+'/BAP1.pptx',finalPath:workspaceDir+'/build/validated/BAP1.pptx',
integrityValidatorPath:S+'/container_tools/inspect_presentation_package_integrity.py',
layoutValidatorPath:S+'/container_tools/inspect_presentation_layout_geometry.py',
layoutArgs:['--expected-slide-size-emu','12192000,6858000','--validate-bullet-geometry','--validate-heading-fit',...requiredNativeTableOwnerSlides.flatMap(n=>['--require-native-table-slide',String(n)])],requiredNativeTableOwnerSlides,
fontPolicy:{basis:'design',families:['Arial','Georgia']},verifyArtifactToolImport:true,receiptPath:stage+'/validation.json'})

