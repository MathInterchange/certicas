// Optional SIQS scoring backend. Only the integer log scores go to the GPU.
const code = `
struct Roots { p:u32, r:u32, s:u32, weight:u32 }
@group(0) @binding(0) var<storage, read> base:array<Roots>;
@group(0) @binding(1) var<storage, read_write> scores:array<atomic<u32>>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) group:vec3u, @builtin(local_invocation_index) lane:u32) {
  let root=base[group.x];
  let length=arrayLength(&scores);
  for(var i=root.r+lane*root.p; i<length; i+=64u*root.p) {
    atomicAdd(&scores[i],root.weight);
  }
  if(root.s!=root.r){
    for(var i=root.s+lane*root.p; i<length; i+=64u*root.p) {
      atomicAdd(&scores[i],root.weight);
    }
  }
}`;
export async function gpuSieve(device) {
  const module = device.createShaderModule({ code });
  const pipeline = await device.createComputePipelineAsync({
    layout: "auto",
    compute: { module, entryPoint: "main" },
  });
  let input, output, read, group;
  function destroy() {
    input?.destroy();
    output?.destroy();
    read?.destroy();
  }
  async function sieve(roots, length) {
    if (
      !input ||
      input.size !== roots.byteLength ||
      output.size !== length * 4
    ) {
      destroy();
      input = device.createBuffer({
        size: roots.byteLength,
        usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_DST,
      });
      output = device.createBuffer({
        size: length * 4,
        usage:
          GPUBufferUsage.STORAGE |
          GPUBufferUsage.COPY_SRC |
          GPUBufferUsage.COPY_DST,
      });
      read = device.createBuffer({
        size: length * 4,
        usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST,
      });
      group = device.createBindGroup({
        layout: pipeline.getBindGroupLayout(0),
        entries: [
          { binding: 0, resource: { buffer: input } },
          { binding: 1, resource: { buffer: output } },
        ],
      });
    }
    device.queue.writeBuffer(input, 0, roots);
    const encoder = device.createCommandEncoder();
    encoder.clearBuffer(output);
    const pass = encoder.beginComputePass();
    pass.setPipeline(pipeline);
    pass.setBindGroup(0, group);
    pass.dispatchWorkgroups(roots.length / 4);
    pass.end();
    encoder.copyBufferToBuffer(output, 0, read, 0, length * 4);
    device.queue.submit([encoder.finish()]);
    await read.mapAsync(GPUMapMode.READ);
    try {
      return new Uint32Array(read.getMappedRange().slice(0));
    } finally {
      read.unmap();
    }
  }
  return { sieve, destroy };
}
