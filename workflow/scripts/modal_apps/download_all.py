import modal

f_rfdiffusion = modal.Function.from_name("rfdiffusion_app", "download_rfdiffusion_data")
print("Downloading RFdiffusion data")   
f_rfdiffusion.remote()
print("Done downloading RFdiffusion data")




