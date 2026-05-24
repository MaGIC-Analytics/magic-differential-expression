# Deployment notes
Based on rand3k repo. This service deploys as **magic-deg**.

The normal deploy path is **CI/CD**: Cloud Run is connected to the `MaGIC-Analytics/magic-deg`
GitHub repo and builds + deploys on push (the trigger lives in GCP, not in this repo). The CLI
steps below are a manual fallback.

## CLI deployment
```
PROJECTID=$(gcloud config get-value project)
docker build . -t gcr.io/$PROJECTID/magic-deg
docker push gcr.io/$PROJECTID/magic-deg
gcloud run deploy magic-deg --image gcr.io/$PROJECTID/magic-deg --platform managed --max-instances 1
```
Manually adjust CPUs and RAM applied to the container as it may be custom. The
DESeq2/edgeR/limma/sva image is large and DE fits can be memory-hungry, so give the service
generous RAM (≥ 2 GiB) and raise the Cloud Run build timeout (the Bioconductor install is slow).


## Manual deployment
Also very easy:
- Log into your gcloud account. 
- Access cloudrun
- Hit deploy new.
- Choose the repository and set it to the dockerfile
- Define your build conditions
- Update the timeout. Default is 10 min. 
- Once built, add mapping to cloud run to add that tool
    - Copy the cname, go to cloud dns under network services. Add the record set for the new tool
