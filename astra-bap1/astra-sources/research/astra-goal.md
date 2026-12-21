# Astra Goal
### AI Tools for Discovery

- Currently using Claude Code (Opus 4.6/5.5) with a trained scaffold for lab work
  - Demonstrated live: Cole suggested a new plot mid-meeting, Opus generated it autonomously while they kept talking
- Switching to Astra over winter break
  - Spent ~1 week on Plus plan; likes it; upgrading to $100/month plan
  - Cole offered to cover a couple months via procurement card; payment attempted during meeting
  - Plan: spend break teaching Astra lab preferences and bioinformatics context
- Cole’s interest: use AI as an open-ended discovery tool, not just a pipeline replacement
  - Give it multimodal data (CUT&RUN, DNA methylation, Hi-C) and ask open-ended questions
  - Holy grail: integrate chromatin conformation, histone modifications, and DNA methylation for 4D insight
  - Findings would then be validated with established methods for publication
- Data available in Mariner-HighSea repo: loops, CUT&RUN peaks, biomodal/EMseq, time course methylation, SDSC bigWigs
  - Plan: sync all CUT&RUN, biomodal, and Hi-C data to VM; let Astra run from Wednesday, check back Saturday
- **Sync CUT&RUN, biomodal, and Hi-C data to VM and run Astra**
  - Start Wednesday, check results Saturday; experiment with Astra's goal feature for open-ended discovery.

---

**Zara Alibhai's mic:**  
Yeah, I mean, tbh, like I can just literally do everything in one month.

**Cole Ferguson:**  
All right. Yeah. I mean, like, I don't know what, what can I, do you need like a credit card?

**Zara Alibhai's mic:**  
Yeah.

**Cole Ferguson:**  
What do you need for that?

**Zara Alibhai's mic:**  
I don't know. I'm on See. Business, paid to pro. Yeah, I can probably like add a thing with Link. I don't know how your R01 works.

**Cole Ferguson:**  
Well, I mean, maybe we can just, can we just like, I mean, I wonder, do you think it would just take a procurement card and just try with this, like, credit card number?

**Zara Alibhai's mic:**  
But Sure, let's try it.

**Cole Ferguson:**  
I just, I haven't, I mean, I could set up Link, but it might take me a little bit of time.

**Zara Alibhai's mic:**  
Okay, sure, uh, whatever, whatever works with your— I don't know how bio people pay for it.

---

**Zara Alibhai's mic:**
For sure. Yeah. Yeah. Mm-hmm. Yeah.

**Cole Ferguson:**
Um, so yeah, I would say like if we can, if we can try to get it to, to do something there, that would be really cool.

**Zara Alibhai's mic:**
Yep.

**Cole Ferguson:**
Okay, give it your best. Yeah, happy to support that. Let's see what you find out. That's really, really fun. Run with it. Yeah, I'm very excited. Let's keep me, you know, let's keep in touch about this. I'm, you know, reading about it on Twitter is like a mix of like excitement and anxiety because it's just like things are moving so fast.

**Zara Alibhai's mic:**
Yep. For sure. Yeah. Yeah. Yeah.

**Cole Ferguson:**
And these models are capable of such incredible things that it's like, you know, I just am excited to at least try throw something at it. You know, we've got this like multi-level data. It seems like something where, where maybe it might be able to give us some insight.

**Zara Alibhai's mic:**
Yeah. Yeah, I mean, I'm literally, I'm just going to, yeah, what I'm going to do is I'm going to sync over all our Cut and Run and like bimodal and like Hi-C data, like onto like my VM. And then I'm just going to give it a go for like Wednesday and then I'll check back on Saturday and see what happens.

**Cole Ferguson:**
Incredible.


---

### AI-assisted discovery pilot

- Claude Code already uses an Opus scaffold to add plots to the HTML report, with the R script run separately. Astra is being evaluated during winter break.
- The proposed use is open-ended discovery across datasets, followed by validation with established methods. Established pipelines remain easier to cite, and researchers must audit AI-generated work.
- The Mariner Hi-C repo already holds loop data, CUT&RUN peaks and bigWigs, adult bimodal data, and newer DNA methylation and time-course data, including additional SDSC bigWigs.
- Raw FASTQ files were considered unnecessarily upstream: alignment is computationally intensive and does not need a model. The goal is to connect histone marks and methylation with Hi-C loop structure.